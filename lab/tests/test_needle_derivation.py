"""Needle derivation tests: the analytic derivation and the inevitability audit.

These tests pin the closed-form needle weight matrix (exact, quadrature-free),
the exact tiling / switch-on / radius identities, the exact aperture
invisibility theorem, the null-mode theorem, the Gram conditioning band, the
trunk reconstruction error and the midpoint transversality sieve.  Together
they verify, to machine precision, every structural consequence of the two
independent design choices (needle count 60, radius-to-length 1/20) on the
repository's own sampler and grids.  Nothing here claims the atmosphere
contains needles; the audit decides what the committed machinery does and
does not force.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

_LAB = Path(__file__).resolve().parents[1]
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from atmospheric_fv import AtmosphericFiniteVolume  # noqa: E402
from needles import NeedleSet  # noqa: E402
from needle_derivation import (  # noqa: E402
    admissible_counts,
    analytic_aperture_matrix,
    axial_footprint,
    axial_gram_condition,
    axial_mode_content,
    needle_transfer,
    needle_z_profiles,
    reconstruction_error,
    radius_identity_checks,
    span_kink_fraction,
    switch_on_grid,
    tiling_count,
    torus_aspect,
    transversality_report,
    z_profile_weights,
    conditioning_sweep,
    midpoint_coincidence,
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


# ---------------------------------------------------------------- identities
def test_tiling_identity_forces_length_from_count():
    # N = 2*pi / (pi/30) = 60 exactly; the SI length is then lz/N exactly.
    n_val = tiling_count(math.pi / 30.0)
    assert abs(n_val - 60.0) < 1e-12
    sim = needle_sim()
    ell = 3000.0 / 60.0
    assert abs(ell * 60 - 3000.0) < 1e-9
    # and the reverse: pi/30 is the unique torus length of count 60
    assert abs(2.0 * math.pi / 60.0 - math.pi / 30.0) < 1e-15


def test_switch_on_identity_and_footprints():
    # footprint n/N is exact, and equals 1 exactly at n* = N
    assert axial_footprint(60, 48) == 0.8
    assert axial_footprint(60, 96) == 1.6
    assert axial_footprint(60, 60) == 1.0
    assert switch_on_grid(60) == 60
    # the committed doubling ladder brackets the lock exactly once
    rungs = (24, 48, 96)
    brackets = [(a, b) for a, b in zip(rungs, rungs[1:]) if a < 60 < b]
    assert brackets == [(48, 96)]


def test_torus_aspect_is_exact():
    assert abs(torus_aspect() - 40.0) < 1e-12


def test_radius_grid_identities_on_committed_geometry():
    checks = radius_identity_checks(6000.0, 3000.0)
    assert abs(checks["radius_m"] - 2.5) < 1e-12
    assert abs(checks["radius_over_dx96"] - 0.04) < 1e-12   # dx(96)/25
    assert abs(checks["radius_over_dz60"] - 0.05) < 1e-12   # dz(60)/20
    assert abs(checks["diameter_over_dx48"] - 0.04) < 1e-12


# ----------------------------------------------------- closed-form weights
def test_z_profile_rows_sum_to_one_including_clamped_ends():
    sim = needle_sim()
    z = sim.z
    prof = needle_z_profiles(z, 60)
    assert prof.shape == (60, 16)
    assert np.max(np.abs(prof.sum(axis=1) - 1.0)) < 1e-14
    # the ground needle sits mostly below the first cell centre at this grid:
    # the clamp edge rule puts its mass on cell 0, exactly as the sampler does
    assert prof[0, 0] == pytest.approx(1.0, abs=1e-14)
    # an interior needle's weights are non-negative and localised
    assert prof[30].min() >= 0.0
    assert prof[30].sum() == pytest.approx(1.0, abs=1e-14)


def test_closed_form_matches_fine_quadrature():
    sim = needle_sim()
    ns = NeedleSet(sim)
    W_exact = analytic_aperture_matrix(sim.x, sim.y, sim.z, ns.count,
                                       ns.length_m)
    W64 = ns.aperture_weight_matrix(n_r=3, n_a=6, n_z=64).toarray()
    Wx = W_exact.toarray()
    # on the committed even-grid alignment every needle span sits between
    # slab midpoints symmetrically, so the brick-2 quadrature reproduces the
    # closed form to machine precision here
    assert float(np.max(np.abs(W64 - Wx))) < 1e-12


def test_z_weights_quadrature_converges_order_two_when_misaligned():
    sim = needle_sim()
    z = sim.z
    # a span placed so the tent kink falls between slab midpoints: the slab
    # midpoint quadrature of the closed form then converges at order 2
    mid, ell = 105.0, 50.0
    w_exact = z_profile_weights(z, mid, ell)

    def slab_quad(n_z):
        offs = ell * ((np.arange(n_z) + 0.5) / n_z - 0.5)
        acc = np.zeros(len(z))
        for o in offs:
            p = mid + o
            pc = min(max(p, z[0]), z[-1])
            fz = (pc - z[0]) / (z[1] - z[0])
            k0 = int(np.clip(np.floor(fz), 0, len(z) - 2))
            wz = fz - k0
            acc[k0] += (1.0 - wz) / n_z
            acc[k0 + 1] += wz / n_z
        return acc

    e16 = float(np.max(np.abs(slab_quad(16) - w_exact)))
    e256 = float(np.max(np.abs(slab_quad(256) - w_exact)))
    assert e256 < 2e-4
    assert e16 / max(e256, 1e-18) > 2.0  # error shrinks at least order ~2


def test_linear_z_field_reads_midpoint_exactly_interior():
    sim = needle_sim()
    z = sim.z
    prof = needle_z_profiles(z, 60)
    # interior needle: the closed-form average of a linear field is its
    # midpoint value (tent partitions unity, symmetric span)
    mid = (30 + 0.5) * 50.0
    read = float(prof[30] @ z)
    assert read == pytest.approx(mid, abs=1e-12)
    # the clamped ground needle at this grid sits wholly below the first
    # cell centre: the sampler's edge rule puts all its mass on cell 0
    assert float(prof[0] @ z) == pytest.approx(float(z[0]), abs=1e-12)


def test_disk_invisibility_holds_for_any_radius_within_the_brick():
    sim = needle_sim()
    rng = np.random.default_rng(7)
    field = rng.standard_normal(sim.q[0].shape)
    H = NeedleSet(sim).sample_matrix().toarray()
    interior = slice(6, 54)
    # mid-height disk only (n_z = 1): radius 30 m sits inside one
    # interpolation brick (dx(16) = 375 m), so the disk average is the
    # point value identically, on any field
    W_small = NeedleSet(sim, radius_m=30.0).aperture_weight_matrix(
        n_r=3, n_a=6, n_z=1).toarray()
    W_big = NeedleSet(sim, radius_m=240.0).aperture_weight_matrix(
        n_r=3, n_a=6, n_z=1).toarray()  # outer ring crosses brick boundaries
    dev_small = float(np.max(np.abs(W_small[interior] @ field.reshape(-1)
                                    - H[interior] @ field.reshape(-1))))
    dev_big = float(np.max(np.abs(W_big[interior] @ field.reshape(-1)
                                  - H[interior] @ field.reshape(-1))))
    assert dev_small < 1e-14
    assert dev_big > 1e-6


# ------------------------------------------------------- null mode theorem
def test_null_mode_belongs_to_the_continuous_antenna():
    # the continuous span average of length lz/N has exact nulls at m = N
    assert abs(needle_transfer(60, 60)) < 1e-15
    # verified numerically by integrating the TRUE mode over interior spans
    # (no sampler involved)
    beta = 2.0 * math.pi * 60.0 / 3000.0
    for k in (10, 30, 50):
        mid = (k + 0.5) * 50.0
        ts = np.linspace(mid - 25.0, mid + 25.0, 4001)
        trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
        avg = complex(trap(np.exp(1j * beta * ts), ts) / 50.0)
        assert abs(avg) < 1e-10


def test_sampled_readout_converges_to_the_design_filter():
    # through the sampler the needle reads the exact interpolant average;
    # for a trunk-resolved mode the deviation from the continuous filter
    # shrinks at second order as the rung refines
    m = 5
    cont = needle_transfer(m, 60)
    devs = {}
    for n_grid in (128, 256):
        dz = 3000.0 / n_grid
        z = (np.arange(n_grid) + 0.5) * dz
        f = np.exp(1j * float(m) * 2.0 * math.pi * z / 3000.0)
        sig = needle_z_profiles(z, 60) @ f
        devs[n_grid] = float(np.max(np.abs(np.abs(sig[6:54]) - abs(cont))))
    assert devs[128] > 2.0 * devs[256]
    # the null mode m = 60 itself is beyond the committed rungs' Nyquist
    # (60 > 48), so the committed grids cannot carry it; on a fine synthetic
    # grid the sampled readout does NOT reproduce the continuous null --
    # measured, not hidden
    dz = 3000.0 / 256
    z = (np.arange(256) + 0.5) * dz
    f60 = np.exp(1j * 60.0 * 2.0 * math.pi * z / 3000.0)
    sig60 = needle_z_profiles(z, 60) @ f60
    assert float(np.max(np.abs(sig60[6:54]))) > 1e-3
    for rung in (24, 48, 96):
        assert 60 > rung / 2


def test_point_probe_without_kink_and_antenna_across_kink():
    sim = needle_sim()
    z = sim.z
    rng = np.random.default_rng(11)
    col = rng.standard_normal(len(z))  # one axial column, any values
    prof = needle_z_profiles(z, 60)
    mids = (np.arange(60) + 0.5) * 50.0
    crossing = [k for k in range(1, 59)
                if np.any(np.abs(z - mids[k]) < 25.0)]
    clean = [k for k in range(1, 59) if k not in crossing]
    assert crossing and clean
    # no kink inside the span: the needle reads the interpolant at its
    # midpoint exactly, on any column (point probe)
    k0 = clean[0]
    idx, wts = _axis_point_weights(z, mids[k0])
    assert float(prof[k0] @ col) == pytest.approx(
        float(np.dot(wts, col[idx])), abs=1e-13)
    # kink inside the span: a genuine span average (deviates from the
    # midpoint readout)
    k1 = crossing[0]
    assert float(prof[k1] @ col) != pytest.approx(
        float(np.dot(wts, col[idx])), abs=1e-6)
    # the antenna fraction is the footprint n/N capped at 1
    frac = span_kink_fraction(z, 60)
    assert frac["footprint_cells"] == 16.0 / 60.0
    assert 0.0 < frac["antenna_fraction"] < 1.0


def _axis_point_weights(z, mid):
    """Point-sampler z-weights at ``mid`` (tent over the bracketing cells)."""
    dz = z[1] - z[0]
    fz = (mid - z[0]) / dz
    k0 = int(np.clip(np.floor(fz), 0, len(z) - 2))
    wz = fz - k0
    return [k0, k0 + 1], [1.0 - wz, wz]


def test_trunk_mode_content_reads_a_pure_mode():
    z = np.linspace(0.0, 3000.0, 48 + 1)[1:]
    f = np.cos(2.0 * math.pi * 3.0 * z / 3000.0)
    content = axial_mode_content(f)
    assert content["m_max_threshold"] == 3


# ------------------------------------------------------ conditioning band
def test_conditioning_full_rank_band():
    sim = needle_sim()
    z = sim.z  # rung 16 for the unit tests; committed rungs in the runner
    # the Gram is full rank iff N <= nz: 60 needles on 16 axial levels are
    # rank deficient (the lattice over-resolves the coarse rung, by design)
    sweep = conditioning_sweep(z, range(4, 25))
    kappas = {node["count"]: node["gram_condition"]
              for node in sweep["curve"]}
    assert sweep["full_rank_limit"] == 16
    assert all(np.isfinite(kappas[c]) for c in range(4, 17))
    assert kappas[16] < 1e12
    assert not np.isfinite(kappas[20])
    assert not np.isfinite(kappas[24])


def test_reconstruction_error_shrinks_to_floor():
    sim = needle_sim()
    z = sim.z
    rng = np.random.default_rng(3)
    f = np.cumsum(rng.standard_normal(len(z)))
    f -= f.mean()
    e12 = reconstruction_error(z, f, 12)
    e60 = reconstruction_error(z, f, 60)
    e240 = reconstruction_error(z, f, 240)
    assert e60 < e12
    assert e240 <= max(e60, 1e-12) * 1.5


# -------------------------------------------------------- transversality
def test_transversality_sieve():
    rep60 = transversality_report(60, (24, 48, 96))
    assert rep60["midpoint_transversal_all"]
    # trivially aligned lattices are excluded by the sieve
    assert midpoint_coincidence(48, 48)
    assert midpoint_coincidence(72, 24)
    adm = admissible_counts((24, 48, 96), 25, 95)
    assert 60 in adm
    assert 48 not in adm
    assert 72 not in adm


# --------------------------------------------------------- NeedleSet API
def test_needle_set_overrides_leave_defaults_untouched():
    sim = needle_sim()
    base = NeedleSet(sim)
    assert base.count == 60
    assert abs(base.radius_m - 2.5) < 1e-12
    assert abs(base.length_m - 50.0) < 1e-12
    probe = NeedleSet(sim, count=30, radius_m=1.0, length_m=100.0)
    assert probe.count == 30
    assert abs(probe.radius_m - 1.0) < 1e-15
    assert abs(probe.length_m - 100.0) < 1e-15
    assert np.allclose(probe.z_points, (np.arange(30) + 0.5) * 100.0)
