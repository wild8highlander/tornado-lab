"""Stage-8 lattice matrix tests (experimental).

The lattice matrix is a research object: the exact semi-discrete Jacobian of
the repository's own RHS on the closed-box lattice.  These tests pin the
parts that are exact today (topology, the per-face Rusanov Jacobian, the
mass and momentum rows of the inviscid block, the Coriolis skew) and mark
the energy row as experimental in the report.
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

from core.atmospheric_fv import AtmosphericFiniteVolume  # noqa: E402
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


def test_inviscid_mass_and_momentum_directional_derivative():
    sim = lattice_sim()
    rng = np.random.default_rng(0)
    dq = rng.standard_normal(sim.q.shape) * 1e-6
    A = LatticeMatrix(sim).assemble(terms={"inviscid"})
    fd = (rhs_inviscid(sim, sim.q + 1e-6 * dq)
          - rhs_inviscid(sim, sim.q - 1e-6 * dq)) / 2e-6
    mat = (A @ dq.ravel()).reshape(sim.q.shape)
    for k in (0, 1, 2, 3):
        assert np.max(np.abs(mat[k] - fd[k])) < 1e-3 * max(1.0, np.max(np.abs(fd[k])))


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
