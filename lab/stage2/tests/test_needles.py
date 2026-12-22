"""Stage-9 needle antenna lattice tests.

The needle layer is an invented construct proposed by the repository owner:
a vertical array of sub-grid probes along the vortex trunk, with the owner's
design numbers (thickness pi/1200, length pi/30 on the repository's 2*pi
torus) mapped to SI.  These tests pin the geometry, the sampling operator
(bit-for-bit against the repository's own trilinear sampler), the aperture
weight matrix (the cylinder measure built from the same sampler), the trunk
reconstruction on analytic vortices, the feedback force and the antenna
matrix.  They do not claim the atmosphere contains such needles.
"""
import math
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
from unified.forward_operator import sample_trilinear  # noqa: E402
from stage2.lattice import LatticeMatrix  # noqa: E402
from stage2.needles import (  # noqa: E402
    NEEDLE_TORUS_LENGTH,
    NEEDLE_TORUS_RADIUS,
    NeedleSet,
    aperture_quadrature,
)

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"


def needle_sim(**extra):
    cfg = {"nx": 16, "ny": 16, "nz": 16,
           "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
           "moisture": True, "periodic_horizontal": True,
           "top_boundary": "moving_wall", "characteristic_boundaries": False,
           "les_enabled": False}
    cfg.update(extra)
    return AtmosphericFiniteVolume(cfg)


def gaussian_trunk(sim, centre=(300.0, -200.0), radius=600.0):
    nx = int(sim.config["nx"]); ny = int(sim.config["ny"]); nz = int(sim.config["nz"])
    X, Y = np.meshgrid(sim.x, sim.y, indexing="ij")
    xc, yc = centre
    wz = 2.0 * np.exp(-((X - xc) ** 2 + (Y - yc) ** 2) / radius ** 2)
    return np.repeat(wz[:, :, None], nz, axis=2)


def test_needle_geometry_maps_the_owner_torus_numbers():
    sim = needle_sim()
    ns = NeedleSet(sim)
    # pi/1200 of the 2*pi horizontal torus on a 6 km domain
    assert abs(ns.radius_m - 6000.0 / 2400.0) < 1e-9
    # pi/30 of the 2*pi vertical torus on a 3 km domain
    assert abs(ns.length_m - 3000.0 / 60.0) < 1e-9
    # 2*pi / (pi/30) needles stacked along the trunk
    assert ns.count == 60
    assert abs(NEEDLE_TORUS_RADIUS - np.pi / 1200.0) < 1e-15
    assert abs(NEEDLE_TORUS_LENGTH - np.pi / 30.0) < 1e-15


def test_sample_matrix_matches_repository_trilinear_sampler():
    sim = needle_sim()
    ns = NeedleSet(sim)
    H = ns.sample_matrix()
    rng = np.random.default_rng(0)
    f = rng.standard_normal(sim.q[0].shape)
    ref = sample_trilinear(f, ns.x, ns.y, ns.z,
                           ns.points[:, 0], ns.points[:, 1], ns.points[:, 2])
    got = H @ f.reshape(-1)
    mask = np.isfinite(ref)
    assert np.max(np.abs(ref[mask] - got[mask])) < 1e-12


def test_needle_signal_reads_solid_body_vorticity():
    sim = needle_sim()
    ns = NeedleSet(sim)
    wz = np.full(sim.q[0].shape, 2.0e-3)
    sig = ns.signals({"wz": wz})
    assert np.allclose(sig["wz"], 2.0e-3, rtol=1e-12)


def test_core_position_shifts_with_the_vortex():
    sim = needle_sim()
    ns = NeedleSet(sim)
    on_axis = ns.core_positions(gaussian_trunk(sim, centre=(0.0, 0.0)))
    off_axis = ns.core_positions(gaussian_trunk(sim, centre=(300.0, -200.0)))
    # the on-axis trunk sits on the needle axis
    assert np.nanmax(np.abs(on_axis[1:-1])) < 1e-9
    # the displaced trunk moves toward the true centre: direction and magnitude
    d = off_axis[1:-1] - on_axis[1:-1]
    true = np.array([300.0, -200.0])
    assert np.all(np.nansum(d * true, axis=1) > 0.0)
    mag = np.nanmedian(np.hypot(d[:, 0], d[:, 1]))
    assert 0.3 * np.hypot(*true) < mag < 1.5 * np.hypot(*true)


def test_trunk_wander_and_tilt_are_zero_on_axis():
    sim = needle_sim()
    ns = NeedleSet(sim)
    tr = ns.trunk(gaussian_trunk(sim, centre=(0.0, 0.0)))
    assert tr["wander_max_m"] < 1e-9
    assert tr["tilt_deg"] == 0.0


def test_feedback_force_vanishes_on_axis_and_points_home():
    sim = needle_sim()
    ns = NeedleSet(sim)
    on_axis = ns.feedback_force(gaussian_trunk(sim, centre=(0.0, 0.0)), gain=1.0)
    assert np.max(np.abs(on_axis)) < 1e-10
    off = ns.feedback_force(gaussian_trunk(sim, centre=(300.0, -200.0)), gain=1.0)
    assert np.max(np.abs(off)) > 0.0
    # at a cell right of the axis the restoring force points west (toward home)
    assert off[0][8, 8, 0] < 0.0


def test_state_sampler_reads_the_variable_major_layout():
    sim = needle_sim()
    ns = NeedleSet(sim)
    Hs = ns.state_sampler(5, aperture=False)
    H = ns.sample_matrix()
    q = sim.q
    assert Hs.shape == (3 * ns.count, 5 * ns.ncells)
    def row(M, i, x):
        return float(M[i] @ x)
    # row r = block*count + needle: block 0 -> rho u, 1 -> rho v, 2 -> rho w
    assert abs(row(Hs, 0, q.ravel()) - float((H @ q[1].reshape(-1))[0])) < 1e-12
    assert abs(row(Hs, 60 + 1, q.ravel()) - float((H @ q[2].reshape(-1))[1])) < 1e-12
    assert abs(row(Hs, 120 + 10, q.ravel()) - float((H @ q[3].reshape(-1))[10])) < 1e-12
    # the aperture sampler has the same layout and reads the same blocks
    Hs_ap = ns.state_sampler(5, aperture=True)
    assert Hs_ap.shape == Hs.shape
    assert abs(row(Hs_ap, 60 + 1, q.ravel()) - float((ns.aperture_weight_matrix()
              @ q[2].reshape(-1))[1])) < 1e-12


def test_antenna_gain_is_finite_square_matrix():
    sim = needle_sim()
    ns = NeedleSet(sim)
    A = LatticeMatrix(sim, les_frozen=True).assemble()
    G = ns.antenna_gain(A, 5)
    assert G.shape == (3 * ns.count, 3 * ns.count)
    assert np.all(np.isfinite(G))
    G_pt = ns.antenna_gain(A, 5, aperture=False)
    assert np.all(np.isfinite(G_pt))


# ------------------------------------------------------------- aperture

def test_aperture_weight_matrix_rows_sum_to_one_and_constants_are_exact():
    sim = needle_sim()
    ns = NeedleSet(sim)
    W = ns.aperture_weight_matrix()
    assert W.shape == (ns.count, ns.ncells)
    row_sums = np.asarray(W.sum(axis=1)).ravel()
    assert np.max(np.abs(row_sums - 1.0)) < 1e-12
    # a constant field reads exactly through the aperture
    f = np.full(sim.q[0].shape, 3.7)
    assert np.allclose(W @ f.reshape(-1), 3.7, rtol=0, atol=1e-12)
    meta = ns.aperture_meta()
    assert meta["points_per_needle"] == 3 * 6 * 4
    assert meta["row_sum_max_error"] < 1e-12


def test_aperture_is_exact_on_linear_fields():
    sim = needle_sim()
    ns = NeedleSet(sim)
    X, Y, Z = np.meshgrid(sim.x, sim.y, sim.z, indexing="ij")
    for f in (1.2 + 0.3 * X - 2.0 * Y + 0.05 * Z, X, Y, Z):
        ap = ns.aperture_weight_matrix() @ f.reshape(-1)
        pt = ns.sample_matrix() @ f.reshape(-1)
        assert np.max(np.abs(ap - pt)) < 1e-10


def test_aperture_row_is_the_quadrature_average_of_the_repo_sampler():
    sim = needle_sim()
    ns = NeedleSet(sim)
    rng = np.random.default_rng(7)
    f = rng.standard_normal(sim.q[0].shape)
    offs, wq = aperture_quadrature(ns.radius_m, ns.length_m, 3, 6, 4)
    W = ns.aperture_weight_matrix()
    read = W @ f.reshape(-1)
    for needle in (2, 17, 57):
        # needles whose aperture lies inside the cell-centre domain
        px, py, pz = ns.points[needle]
        ref = 0.0
        for (ox, oy, oz), w1 in zip(offs, wq):
            ref += w1 * float(sample_trilinear(
                f, ns.x, ns.y, ns.z,
                np.array([px + ox]), np.array([py + oy]),
                np.array([pz + oz]))[0])
        assert abs(float(read[needle]) - ref) < 1e-10


def test_disk_quadrature_moments_match_the_continuum_disk():
    r_n = 2.5
    offs, w = aperture_quadrature(r_n, 50.0, n_r=3, n_a=6, n_z=1)
    x = offs[:, 0]
    # second moment is exact (midpoint in the area coordinate, n_a >= 3)
    assert abs(float(np.sum(w * x * x)) - r_n ** 2 / 4.0) < 1e-12
    # fourth moment converges to the continuum disk value r_n^4 / 8
    def fourth(n_r):
        o, ww = aperture_quadrature(r_n, 50.0, n_r=n_r, n_a=24, n_z=1)
        return float(np.sum(ww * o[:, 0] ** 4))
    err_coarse = abs(fourth(2) - r_n ** 4 / 8.0)
    err_fine = abs(fourth(24) - r_n ** 4 / 8.0)
    assert err_fine < err_coarse
    assert err_fine < 1e-3 * r_n ** 4


def test_length_aperture_switches_on_as_the_grid_refines():
    # f(z) = cos(z/600): the 50 m needle body averages the field along z.
    # At dz = 125 m (grid 24) the body sits inside one interpolation brick;
    # at dz = 3000/64 = 46.9 m it spans cells, so the aperture readout
    # genuinely differs from the axis readout.
    fields = {}
    for n in (24, 64):
        sim = needle_sim(nx=n, ny=n, nz=n)
        ns = NeedleSet(sim)
        Z = np.broadcast_to(sim.z[None, None, :], sim.q[0].shape)
        f = np.cos(Z / 600.0)
        ap = ns.aperture_weight_matrix() @ f.reshape(-1)
        pt = ns.sample_matrix() @ f.reshape(-1)
        fields[n] = float(np.max(np.abs(ap - pt)))
    assert fields[64] > fields[24]
    assert fields[64] > 1e-6
