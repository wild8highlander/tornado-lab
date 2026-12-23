"""Stage-8 lattice matrix tests.

The lattice matrix is the exact semi-discrete Jacobian of the repository's
own RHS on the closed-box lattice.  The 2.2 energy-row repair (wrap-face
single-sided routing, wall-pressure brick, primitive-velocity viscous
closures, gravity energy coupling, tracer cross couplings, conduction
block) is pinned here by full-vector and per-row directional checks; the
residual floor of those checks is the double-precision central-difference
noise of the solver RHS itself (~1e-5 relative), not a Jacobian error.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

_LAB = Path(__file__).resolve().parents[2]
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from core.atmospheric_fv import (  # noqa: E402
    AtmosphericFiniteVolume, split_conductivity)
from stage2.lattice import Lattice, LatticeMatrix, rusanov_face_jacobian  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"


def lattice_sim(**extra):
    cfg = {"nx": 8, "ny": 8, "nz": 8,
           "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
           "moisture": False, "ambient_wind": False,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False,
           "dynamic_viscosity_pa_s": 1e-30}
    cfg.update(extra)
    return AtmosphericFiniteVolume(cfg)


def moist_lattice_sim(**extra):
    from unified.moisture import MoistAtmosphericFiniteVolume
    cfg = {"nx": 8, "ny": 8, "nz": 8,
           "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
           "moisture": True, "ambient_wind": True,
           "frame_velocity_east_ms": 9.108, "frame_velocity_north_ms": 2.789,
           "frame_bearing_deg": 72.974, "seed_cyclonic": True,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False}
    cfg.update(extra)
    return MoistAtmosphericFiniteVolume(cfg)


def rhs_inviscid(sim, q):
    rho, u, p, T = sim.primitive(q)
    out = np.zeros_like(q)
    for axis, h in enumerate(sim.spacing):
        qp = sim._pad_axis(q, axis)
        left = np.take(qp, range(qp.shape[axis + 1] - 1), axis=axis + 1)
        right = np.take(qp, range(1, qp.shape[axis + 1]), axis=axis + 1)
        qbp = sim._pad_axis(sim.q_ambient, axis)
        qbl = np.take(qbp, range(qbp.shape[axis + 1] - 1), axis=axis + 1)
        qbr = np.take(qbp, range(1, qbp.shape[axis + 1]), axis=axis + 1)
        face = sim._euler_face_flux(left, right, axis, qbl, qbr)
        if axis == 2:
            face[:, :, :, 0] = 0.0
            face[3, :, :, 0] = sim.primitive(np.take(q, 0, axis=3))[2]
            face[:, :, :, -1] = 0.0
            face[3, :, :, -1] = sim.primitive(np.take(q, -1, axis=3))[2]
        lo = np.take(face, range(face.shape[axis + 1] - 1), axis=axis + 1)
        hi = np.take(face, range(1, face.shape[axis + 1]), axis=axis + 1)
        out -= (hi - lo) / h
    return out


def test_lattice_topology_counts():
    sim = lattice_sim()
    lat = Lattice(sim)
    assert lat.ncells == 512
    for axis, n in enumerate((8, 8, 8)):
        top = lat.axes[axis]
        assert top["n_faces"] == int(np.prod([s + (1 if i == axis else 0)
                                              for i, s in enumerate((8, 8, 8))]))
        assert len(top["left_cell"]) == top["n_faces"]
    # lateral faces are periodic cells, z faces are walls
    assert set(lat.axes[0]["left_mode"]) == {"cell"}
    assert set(lat.axes[0]["right_mode"]) == {"cell"}
    assert "wall" in set(lat.axes[2]["left_mode"])
    assert "wall" in set(lat.axes[2]["right_mode"])
    # the periodic wrap pairs each boundary plane with the neighbour column
    top = lat.axes[0]
    lo_face = int(np.ravel_multi_index((0, 3, 4), top["shape_f"]))
    hi_face = int(np.ravel_multi_index((8, 3, 4), top["shape_f"]))
    cell_lo = (7 * 8 + 3) * 8 + 4
    cell_hi = (0 * 8 + 3) * 8 + 4
    assert top["left_cell"][lo_face] == cell_lo
    assert top["right_cell"][lo_face] == cell_hi
    assert top["left_cell"][hi_face] == cell_lo
    assert top["right_cell"][hi_face] == cell_hi
    # ...and the y-axis wrap substitutes j, not i
    top_y = lat.axes[1]
    fy = int(np.ravel_multi_index((3, 0, 4), top_y["shape_f"]))
    assert top_y["left_cell"][fy] == (3 * 8 + 7) * 8 + 4


def test_rusanov_face_jacobian_matches_finite_difference():
    sim = lattice_sim()
    rng = np.random.default_rng(3)
    for axis in range(3):
        r = np.random.default_rng(10 + axis)
        rho = 1.0 + 0.1 * r.standard_normal((1,))
        u = 0.2 * r.standard_normal((3, 1))
        p = 1e5 * (1 + 0.05 * r.standard_normal((1,)))
        ql = np.zeros((5, 1)); ql[0] = rho; ql[1:4] = rho * u
        ql[4] = p / (sim.gamma - 1) + 0.5 * rho * np.sum(u * u, axis=0)
        qr = ql * (1.0 + 0.05 * rng.standard_normal(ql.shape))
        qa = sim.q_ambient[:, 0, 0, 0].reshape(5, 1)
        JL, JR = rusanov_face_jacobian(ql, qr, qa, qa, axis, sim.gamma)
        eps = 1e-7
        dql = rng.standard_normal((5, 1)) * 1e-4
        dqr = rng.standard_normal((5, 1)) * 1e-4
        f = lambda a, b: sim._euler_face_flux(a, b, axis, qa, qa)
        fd = (f(ql + eps * dql, qr + eps * dqr)
              - f(ql - eps * dql, qr - eps * dqr)) / (2 * eps)
        pred = JL[:, :, 0] @ dql + JR[:, :, 0] @ dqr
        assert np.max(np.abs(pred - fd)) < 1e-2 * max(1.0, np.max(np.abs(fd)))


def test_inviscid_block_matches_finite_difference_all_rows():
    """Mass, momentum and ENERGY rows of the inviscid block, incl. wall flux."""
    sim = lattice_sim()
    rng = np.random.default_rng(0)
    dq = rng.standard_normal(sim.q.shape) * 1e-6
    A = LatticeMatrix(sim).assemble(terms={"inviscid"})
    fd = (rhs_inviscid(sim, sim.q + 1e-3 * dq)
          - rhs_inviscid(sim, sim.q - 1e-3 * dq)) / 2e-3
    mat = (A @ dq.ravel()).reshape(sim.q.shape)
    for k, name in enumerate(("rho", "rho_u", "rho_v", "rho_w", "E")):
        rel = (np.linalg.norm(mat[k] - fd[k])
               / max(np.linalg.norm(fd[k]), 1e-30))
        assert rel < 1e-4, f"inviscid row {name} relative error {rel:.3e}"


def test_full_directional_check_dry():
    sim = lattice_sim()
    rng = np.random.default_rng(1)
    dq = rng.standard_normal(sim.q.shape) * 1e-3
    check = LatticeMatrix(sim).directional_check(dq, eps=1e-4)
    assert check["relative_error"] < 1e-5


def test_full_directional_check_moist():
    sim = moist_lattice_sim()
    rng = np.random.default_rng(0)
    dq = rng.standard_normal(sim.q.shape) * 1e-4
    dw = rng.standard_normal(sim.w_v.shape) * 1e-4
    check = LatticeMatrix(sim).directional_check(dq, dw, eps=1e-4)
    assert check["relative_error"] < 1e-4


def test_energy_row_exact_at_committed_configuration():
    """The 2.2 energy row: per-row residual of the assembled Jacobian."""
    sim = moist_lattice_sim()
    mat = LatticeMatrix(sim)
    A = mat.assemble()
    rng = np.random.default_rng(2)
    dq = rng.standard_normal(sim.q.shape) * 1e-4
    dw = rng.standard_normal(sim.w_v.shape) * 1e-4
    eps = 1e-4
    q0 = np.array(sim.q, dtype=float)
    w0 = np.array(sim.w_v, dtype=float)
    sim.w_v = w0 + eps * dw
    r1 = sim.rhs(q0 + eps * dq)
    rho1, u1, p1, T1 = sim.primitive(q0 + eps * dq)
    t1 = sim._tracer_rhs(u1)
    sim.w_v = w0 - eps * dw
    r2 = sim.rhs(q0 - eps * dq)
    rho2, u2, p2, T2 = sim.primitive(q0 - eps * dq)
    t2 = sim._tracer_rhs(u2)
    sim.w_v = w0
    fd = np.concatenate([((r1 - r2) / (2 * eps)).ravel(),
                         ((t1 - t2) / (2 * eps)).ravel()])
    mv = A @ np.concatenate([dq.ravel(), dw.ravel()])
    N = dq[0].size
    for k, name in enumerate(("rho", "rho_u", "rho_v", "rho_w", "E", "tracer")):
        rel = (np.linalg.norm(mv[k * N:(k + 1) * N] - fd[k * N:(k + 1) * N])
               / max(np.linalg.norm(fd[k * N:(k + 1) * N]), 1e-30))
        assert rel < 1e-4, f"row {name} relative error {rel:.3e}"


def test_viscous_blocks_at_elevated_viscosity():
    """Primitive-velocity closures, wall shear and row shifts, FD-validated."""
    sim = lattice_sim(dynamic_viscosity_pa_s=1e6)
    rng = np.random.default_rng(1)
    dq = rng.standard_normal(sim.q.shape) * 1e-3
    check = LatticeMatrix(sim).directional_check(dq, eps=1e-4)
    assert check["relative_error"] < 1e-4


def test_conduction_block_matches_linear_fd():
    """The conduction source is linear in q with frozen kappa: exact FD."""
    sim = lattice_sim(dynamic_viscosity_pa_s=1.0)
    A = LatticeMatrix(sim).assemble(terms={"conduction"})
    rng = np.random.default_rng(5)
    dq = rng.standard_normal(sim.q.shape) * 1e-3

    def cond_source(q):
        rho, u, p, T = sim.primitive(q)
        kappa = split_conductivity(
            np.full_like(rho, sim.config["dynamic_viscosity_pa_s"]),
            np.zeros_like(rho), sim.cp,
            sim.config["prandtl"], sim.config["turbulent_prandtl"])
        return sim._conduction_divergence(T, kappa) - sim._background_conduction

    h = 1e-6
    fd = (cond_source(sim.q + h * dq) - cond_source(sim.q - h * dq)) / (2 * h)
    mv = (A @ dq.ravel()).reshape(sim.q.shape)[4]
    rel = np.linalg.norm(mv - fd) / max(np.linalg.norm(fd), 1e-30)
    assert rel < 1e-6


def test_coriolis_block_is_skew():
    sim = lattice_sim(rotation=True, coriolis_f_s1=1e-4)
    A = LatticeMatrix(sim).assemble(terms={"coriolis"}).toarray()
    # A_cor maps (rho u, rho v) -> f (rho v, -rho u); the 2x2 block is skew.
    N = sim.config["nx"] * sim.config["ny"] * sim.config["nz"]
    block = A[N:3 * N, N:3 * N]
    assert np.max(np.abs(block + block.T)) < 1e-12


def test_lattice_rejects_characteristic_boundary():
    with pytest.raises(ValueError):
        Lattice(AtmosphericFiniteVolume({"nx": 8, "ny": 8, "nz": 8,
                                         "characteristic_boundaries": True,
                                         "periodic_horizontal": False}))
