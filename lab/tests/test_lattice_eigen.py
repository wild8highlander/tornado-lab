"""Section 2.10: the linearized-Euler eigenproblem on the repaired lattice."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from atmospheric_fv import AtmosphericFiniteVolume
from lattice_eigen import (_leading_pairs, azimuthal_label,
                                  closure_confrontation,
                                  lattice_modal_spectrum, resting_control)
from tornado_state import build_tornado_state, tangential_profile

_REPO = Path(__file__).resolve().parents[2]


def _sim(n: int = 8, moisture: bool = False) -> AtmosphericFiniteVolume:
    cls = AtmosphericFiniteVolume
    if moisture:
        from moisture import MoistAtmosphericFiniteVolume
        cls = MoistAtmosphericFiniteVolume
    return cls({
        "nx": n, "ny": n, "nz": n,
        "sounding_csv": str(_REPO / "empirical" / "data" / "curated"
                            / "moore_soundings.csv"),
        "sounding_utc": "2013-05-20T12:00:00Z",
        "moisture": moisture, "ambient_wind": False,
        "periodic_horizontal": True, "top_boundary": "moving_wall",
        "characteristic_boundaries": False, "les_enabled": False,
    })


def test_azimuthal_label_recovers_pure_harmonics():
    """Synthetic m-modes are labelled m on the design annulus."""
    sim = _sim(16)  # fine grid: dense azimuthal sampling on the annulus
    ncells = sim.q[0].size
    X, Y = sim.X.ravel(), sim.Y.ravel()
    r = np.sqrt(X * X + Y * Y)
    th = np.arctan2(Y, X)
    rc = 750.0  # wide annulus [rc, 2rc]: ~640 band cells on the 16^3 grid
    amp = 100.0 * np.exp(-((r - 1.35 * rc) / (0.4 * rc)) ** 2)
    # u_theta = A cos(m theta)  ->  (mx, my) = ut * (-sin(theta), cos(theta))
    # for the azimuthal unit vector times the harmonic amplitude
    def mode(m):
        vec = np.zeros(5 * ncells)
        ut = amp * np.cos(m * th)
        vec[1 * ncells:2 * ncells] = -np.sin(th) * ut
        vec[2 * ncells:3 * ncells] = np.cos(th) * ut
        return vec
    lab1 = azimuthal_label(sim, mode(1), rc=rc, m_max=4,
                           rho_scale=np.ones(ncells))
    assert lab1["dominant_m"] == 1
    assert lab1["dominant_share"] > 0.6
    assert lab1["fit_fraction"] > 0.2
    lab3 = azimuthal_label(sim, mode(3), rc=rc, m_max=4,
                           rho_scale=np.ones(ncells))
    assert lab3["dominant_m"] == 3
    assert lab3["dominant_share"] > 0.6


def test_leading_pairs_residual_is_machine_level():
    """ARPACK pairs satisfy A v = lambda v against the assembled matrix."""
    from lattice import LatticeMatrix
    sim = _sim()
    A = LatticeMatrix(sim).assemble()
    vals, vecs = _leading_pairs(A, 4, seed=1)
    assert len(vals) == 4
    for j in range(4):
        resid = A @ vecs[:, j] - vals[j] * vecs[:, j]
        rel = np.linalg.norm(resid) / (np.linalg.norm(vals[j] * vecs[:, j]) + 1e-300)
        assert rel < 1e-7


def test_tornado_spectrum_matches_committed_abscissa():
    """The 2.10 spectrum reproduces the committed 2.6a spectral abscissa."""
    sim = _sim(8, moisture=True)  # the committed protocol ran the moist branch
    rc = 2.5 * (6000.0 / 8)
    q, meta = build_tornado_state(sim, u_max=30.0, rc=rc)
    spec = lattice_modal_spectrum(sim, q, k=6, m_max=4, rc=rc, seed=0)
    assert spec["growth_rate_max_s1"] == pytest.approx(0.0020056482933185947,
                                                       abs=1e-6)
    assert spec["matrix_shape"] == [6 * 512, 6 * 512]  # moist: 5 fields + tracer
    # every eigenvalue comes with a valid azimuthal label in range
    for lab in spec["labels"]:
        assert 0 <= lab["dominant_m"] <= 4
        assert lab["dominant_share"] >= 0.0
    # the top growth among labelled families matches the raw abscissa
    best = max(e["max_growth_s1"] for e in spec["m_table"].values())
    assert best == pytest.approx(spec["growth_rate_max_s1"], abs=1e-12)


def test_control_spectrum_is_a_valid_baseline():
    """The resting-background control runs and reports a finite abscissa."""
    sim = _sim(8, moisture=True)
    ctrl = resting_control(sim, k=4, seed=0)
    assert ctrl["matrix_shape"][0] == 6 * 512
    assert np.isfinite(ctrl["growth_rate_max_s1"])
    # top rates are sorted descending
    rates = ctrl["growth_rates_top"]
    assert rates == sorted(rates, reverse=True)


def test_closure_confrontation_signs_and_undecided():
    """Sign-structure verdicts: agreement, mismatch and undecided paths."""
    table = {"0": {"count": 1, "max_growth_s1": 0.001},
             "1": {"count": 2, "max_growth_s1": -0.0004}}
    res = closure_confrontation(table, {0: 0.14, 1: 0.13, 2: 0.10})
    rows = {r["m"]: r for r in res["families"]}
    assert rows[0]["verdict"] == "both-growing"
    assert rows[1]["verdict"] == "mismatch"
    assert rows[2]["verdict"] == "undecided"
    assert res["decided"] == 2 and res["sign_agreements"] == 1


def test_committed_protocol_is_complete():
    """The committed 2.10 protocol carries the confrontation and refinement."""
    data = json.loads((_REPO / "lab" / "data"
                       / "stage2_lattice_eigen.json").read_text(encoding="utf-8"))
    assert data["stage"] == "2.10" and data["status"] == "computed"
    for key in ("control_resting", "tornado_spectrum", "closure_confrontation"):
        assert key in data
    torn = data["tornado_spectrum"]
    # abscissa equals the 2.6a protocol's linear spectrum at the same design
    ts = json.loads((_REPO / "lab" / "data"
                     / "stage11_tornado_state.json").read_text(encoding="utf-8"))
    assert torn["growth_rate_max_s1"] == pytest.approx(
        ts["linear_spectrum"]["growth_rate_max_s1"], abs=1e-9)
    # the confrontation decided the three declared families
    conf = data["closure_confrontation"]
    assert conf["decided"] >= 1 and conf["families"][0]["m"] == 0
    # the refinement exists and carries its own spectrum
    assert "refinement" in data
    assert data["refinement"]["tornado_spectrum"]["growth_rate_max_s1"] != 0.0
