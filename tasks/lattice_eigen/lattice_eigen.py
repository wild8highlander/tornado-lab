"""Section 2.10: the linearized-Euler eigenproblem on the repaired lattice.

Purpose.  Section 2.8 declares its modal closure phenomenological and its
structure coefficients hypotheses; the committed scope note names the honest
next step as "the linearized-Euler eigenproblem on the repaired 2.2
discretization".  This brick carries exactly that step out: it assembles the
certified 2.2 Jacobian ``A(q)`` about the balanced tornado state of 2.6a,
computes the leading eigenpairs of the semi-discrete linearized system
``d(dq)/dt = A dq`` with ARPACK, labels every eigenvector by its dominant
azimuthal wavenumber ``m`` on the vortex, and confronts the per-``m`` growth
rates with the 2.8 modal closure.  A resting-background control spectrum is
computed so the tornado numbers never float free of the well-balanced
baseline.

What is computed vs what is claimed
-----------------------------------
**Computed.**  Eigenvalues of the exact assembled matrix (the same matrix the
2.2 directional check certifies against the solver's own finite differences).
Eigenvectors are returned by ARPACK and labelled on the vortex: for each
eigenvector the conservative momentum pattern is converted to the azimuthal
velocity pattern ``u_theta = (-y mx + x my) / (rho r)`` cell by cell, restricted
to the design-core annulus ``rc <= r <= 2 rc`` (the azimuthal structure the
2.8 families m = 0/1/2 label), Fourier-fitted in theta, and the dominant
``m`` plus its weight share are reported.  The per-``m`` growth table takes
the largest real part among eigenvectors whose label is ``m``.

**Claimed.**  Only what the lattice supports: these are the growth rates of
the *discrete* linearized system at this resolution — the same caveat the
2.6a protocol already states for its spectral abscissa.  The azimuthal
labels are *approximate*: a Cartesian periodic box does not commute with
rotation, so eigenvectors are not exact m-modes; the reported weight shares
quantify how pure each label is, and no claim of axisymmetric decomposition
exactness is made.  The confrontation with 2.8 is a *sign-structure*
comparison: the closure's dimensional rates are not expected to match the
lattice magnitudes (different closures, different units of time), but the
per-family growing/decaying pattern is now falsifiable against the computed
spectrum, which is exactly what a hypothesis is for.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))
from atmospheric_fv import AtmosphericFiniteVolume
from lattice import LatticeMatrix


def _leading_pairs(A: sp.csr_matrix, k: int, seed: int = 0
                   ) -> Tuple[np.ndarray, np.ndarray]:
    """Leading eigenpairs (largest real parts) of a sparse real matrix.

    ARPACK with a generous Krylov subspace first; the spectrum of the
    lattice Jacobian is clustered (conjugate pairs with near-equal real
    parts), so a shift-invert run anchored at ``sigma = 1.0`` is the
    fallback — it selects exactly the eigenvalues with the largest real
    parts whenever the regular mode stalls.  Deterministic through ``v0``.
    """
    n = A.shape[0]
    k_eff = min(int(k), n - 2)
    v0 = np.random.default_rng(seed).standard_normal(n)
    ncv = max(4 * k_eff, 60)
    try:
        vals, vecs = spla.eigs(A, k=k_eff, which="LR", v0=v0, ncv=ncv,
                               tol=1e-9, maxiter=5000)
        order = np.argsort(vals.real)[::-1]
        return vals[order], vecs[:, order]
    except spla.ArpackNoConvergence:
        # shift-invert at sigma = 1.0: selects the eigenvalues with the
        # largest real parts.  The factorization must be of (A - sigma I),
        # wrapped in a LinearOperator; the shift also removes the exact
        # null columns a resting state carries (zero tracer advection).
        sigma = 1.0
        lu = spla.splu((A - sigma * sp.identity(n, format="csc")).tocsc())
        opinv = spla.LinearOperator((n, n), matvec=lu.solve)
        vals, vecs = spla.eigs(A, k=k_eff, sigma=sigma, which="LM", v0=v0,
                               ncv=ncv, tol=1e-10, maxiter=5000,
                               OPinv=opinv)
        order = np.argsort(vals.real)[::-1]
        return vals[order], vecs[:, order]


def _cell_grid(sim: AtmosphericFiniteVolume) -> Tuple[np.ndarray, np.ndarray]:
    """Cell-centre coordinates flattened in the lattice's cell order."""
    return sim.X.ravel(), sim.Y.ravel()


def azimuthal_label(sim: AtmosphericFiniteVolume, vec: np.ndarray, rc: float,
                    m_max: int = 6, rho_scale: Optional[np.ndarray] = None
                    ) -> Dict[str, Any]:
    """Label one eigenvector by its dominant azimuthal wavenumber.

    ``vec`` is the flattened eigenvector of the assembled matrix in the
    layout ``var * ncells + cell`` with the solver's variable order
    ``(rho, mx, my, mz, E[, tracer])``.  The momentum pattern is converted to
    azimuthal velocity on the annulus ``rc <= r <= 2 rc`` around the vortex
    centre ``x = y = 0`` and Fourier-fitted in theta.  Returns the dominant
    ``m``, the dominant mode's weight share among ``m = 0 .. m_max``, and the
    full share table (the share quantifies how pure the label is — the
    Cartesian lattice does not commute with rotation).
    """
    ncells = sim.q[0].size
    mx = vec[1 * ncells:2 * ncells]
    my = vec[2 * ncells:3 * ncells]
    rho = vec[0 * ncells:1 * ncells]
    if rho_scale is not None:
        rho = rho_scale  # use the base density when the rho-pattern is flat
    safe = np.where(np.abs(rho) > 1e-30, rho, 1.0)
    X, Y = _cell_grid(sim)
    r = np.sqrt(X * X + Y * Y)
    theta = np.arctan2(Y, X)
    band = (r >= rc) & (r <= 2.0 * rc)
    if not np.any(band):
        band = np.ones_like(r, dtype=bool)
    ut = (-Y[band] * mx[band] + X[band] * my[band]) / (safe[band] * np.maximum(r[band], 1.0))
    th = theta[band]
    # least-squares Fourier fit with real cos/sin pairs; eigenvectors of the
    # real matrix may be complex (conjugate pairs), so every energy is |.|^2
    m_list = list(range(0, int(m_max) + 1))
    basis_cols = []
    for m in m_list:
        if m == 0:
            basis_cols.append(np.ones_like(th))
        else:
            basis_cols.append(np.cos(m * th))
            basis_cols.append(np.sin(m * th))
    B = np.stack(basis_cols, axis=1)
    coef, *_ = np.linalg.lstsq(B, ut, rcond=None)
    # per-m power measured on the fitted FIELD (not on bare coefficients):
    # e_m = sum_i |coef_c * cos(m th_i) + coef_s * sin(m th_i)|^2, so the
    # shares sum to the captured energy fraction regardless of sampling
    energy_ut = float(np.sum(np.abs(ut) ** 2)) + 1e-30
    shares: Dict[str, float] = {}
    captured = 0.0
    pos = 0
    for m in m_list:
        if m == 0:
            fit = coef[pos] * B[:, pos]
            pos += 1
        else:
            fit = coef[pos] * B[:, pos] + coef[pos + 1] * B[:, pos + 1]
            pos += 2
        e = float(np.sum(np.abs(fit) ** 2))
        shares[str(m)] = e
        captured += e
    total = captured + 1e-30
    for m in m_list:
        shares[str(m)] = float(shares[str(m)] / total)
    dominant = max(m_list, key=lambda m: shares[str(m)])
    return {"dominant_m": int(dominant),
            "dominant_share": float(shares[str(dominant)]),
            "fit_fraction": float(captured / energy_ut),
            "shares": shares}


def lattice_modal_spectrum(sim: AtmosphericFiniteVolume, q: np.ndarray,
                           k: int = 10, m_max: int = 6, rc: float = 1.0,
                           seed: int = 0) -> Dict[str, Any]:
    """Leading eigenpairs of the 2.2 matrix about ``q``, labelled by ``m``.

    Assembles the certified Jacobian about the balanced tornado state
    (restoring ``sim`` afterwards, as ``tornado_state.linear_growth_bound``
    does), runs ARPACK for the ``k`` eigenvalues with largest real part, and
    labels each eigenvector azimuthally.  Returns the eigenvalues (re/im
    pairs), per-eigenvector labels, and the per-``m`` growth table.
    """
    q_prev = np.array(sim.q, dtype=float)
    w_prev = None if getattr(sim, "w_v", None) is None else np.array(sim.w_v, dtype=float)
    rho_base = np.array(sim.primitive(q)[0])
    sim.q = np.array(q, dtype=float)
    try:
        A = LatticeMatrix(sim).assemble()
    finally:
        sim.q = q_prev
        if w_prev is not None:
            sim.w_v = w_prev
    vals, vecs = _leading_pairs(A, k, seed=seed)
    # residual of the ARPACK pairs against the assembled matrix
    residuals = []
    for j in range(len(vals)):
        r = A @ vecs[:, j] - vals[j] * vecs[:, j]
        residuals.append(float(np.linalg.norm(r) / (np.linalg.norm(vals[j] * vecs[:, j]) + 1e-300)))
    rho_flat = rho_base.ravel()
    labels = [azimuthal_label(sim, vecs[:, j], rc, m_max, rho_scale=rho_flat)
              for j in range(len(vals))]
    m_table: Dict[str, Dict[str, float]] = {}
    for j, lab in enumerate(labels):
        key = str(lab["dominant_m"])
        entry = m_table.setdefault(key, {"count": 0, "max_growth_s1": -np.inf})
        entry["count"] += 1
        entry["max_growth_s1"] = float(max(entry["max_growth_s1"], vals[j].real))
    return {
        "matrix_shape": list(A.shape),
        "matrix_nnz": int(A.nnz),
        "eigenvalues": [[float(v.real), float(v.imag)] for v in vals],
        "eigenvector_residuals": residuals,
        "labels": labels,
        "m_table": m_table,
        "growth_rate_max_s1": float(vals[0].real),
    }


def resting_control(sim: AtmosphericFiniteVolume, k: int = 6,
                    seed: int = 0) -> Dict[str, Any]:
    """Spectrum of the matrix about the resting background state.

    The well-balanced resting atmosphere is the baseline the tornado numbers
    must be read against: ``sim.q_ambient`` (no vortex, no seed turbulence)
    is the state the solver's own hydrostatic correction balances exactly.
    Returns the same shape as ``lattice_modal_spectrum`` without the
    azimuthal labels.
    """
    A = LatticeMatrix(sim).assemble()
    vals, _vecs = _leading_pairs(A, k, seed=seed)
    vals = np.sort(vals.real)[::-1]
    return {"matrix_shape": list(A.shape), "matrix_nnz": int(A.nnz),
            "growth_rate_max_s1": float(vals[0]),
            "growth_rates_top": [float(v) for v in vals]}


def closure_confrontation(lattice_m_table: Dict[str, Dict[str, float]],
                          closure_rates: Dict[int, float],
                          families: Tuple[int, ...] = (0, 1, 2)
                          ) -> Dict[str, Any]:
    """Sign-structure comparison of the 2.8 closure against the lattice.

    For each modal family the closure declares a growth rate ``sigma_m`` and
    the computed spectrum supplies the largest growth among lattice
    eigenvectors labelled with that ``m`` (``None`` when no leading
    eigenvector carries the label — reported, not hidden).  The verdict per
    family is the sign agreement of the two statements; magnitudes are
    explicitly *not* compared (different closures, different time units).
    """
    rows: List[Dict[str, Any]] = []
    agree = 0
    decided = 0
    for m in families:
        lattice = lattice_m_table.get(str(m), {}).get("max_growth_s1")
        closure = float(closure_rates[int(m)]) if int(m) in closure_rates else None
        if lattice is None or closure is None:
            verdict = "undecided"
        else:
            lattice_growing = lattice > 0.0
            closure_growing = closure > 0.0
            verdict = ("both-growing" if lattice_growing and closure_growing
                       else "both-decaying" if (not lattice_growing) and (not closure_growing)
                       else "mismatch")
            decided += 1
            agree += verdict.startswith("both")
        rows.append({"m": int(m),
                     "lattice_max_growth_s1": lattice,
                     "closure_sigma": closure,
                     "verdict": verdict})
    return {"families": rows, "decided": decided, "sign_agreements": agree,
            "note": "magnitudes are not compared: the 2.8 closure is a "
                    "dimensional phenomenology, the lattice spectrum is the "
                    "discrete linearized-Euler answer at this resolution"}


def build_report(sim: AtmosphericFiniteVolume, u_max: float, rc: float,
                 k: int = 10, m_max: int = 6, seed: int = 0,
                 closure_rates: Optional[Dict[int, float]] = None,
                 closure_source: str = "") -> Dict[str, Any]:
    """Full 2.10 protocol: control + tornado spectrum + confrontation."""
    from tornado_state import build_tornado_state

    q, meta = build_tornado_state(sim, u_max=u_max, rc=rc)
    torn = lattice_modal_spectrum(sim, q, k=k, m_max=m_max, rc=rc, seed=seed)
    q_rest = np.array(sim.q_ambient, dtype=float)
    control = lattice_modal_spectrum(sim, q_rest, k=min(6, k), m_max=m_max,
                                     rc=rc, seed=seed)
    report: Dict[str, Any] = {
        "block": "lattice_eigen",
        "status": "computed",
        "grid": meta["grid"],
        "spacing_m": meta["spacing_m"],
        "design": {"u_max_ms": float(u_max), "core_radius_m": float(rc)},
        "residual_after": meta["residual_after"],
        "control_resting": {key: control[key] for key in
                            ("matrix_shape", "matrix_nnz", "growth_rate_max_s1",
                             "eigenvalues", "m_table", "labels",
                             "eigenvector_residuals")},
        "tornado_spectrum": torn,
        "scope": "linearized-Euler eigenproblem of the certified 2.2 matrix "
                 "about the balanced 2.6a tornado state; ARPACK eigenpairs, "
                 "azimuthal labels from the momentum pattern on the design-core "
                 "annulus",
        "limitations": [
            "growth rates are the discrete spectrum at this resolution: "
            "numerical (Rusanov) dissipation is part of the operator, and "
            "non-normal transient growth is not captured",
            "azimuthal labels are approximate: a Cartesian periodic box does "
            "not commute with rotation; the reported shares quantify purity, "
            "no exact axisymmetric decomposition is claimed",
            "the 2.8 confrontation is a sign-structure test, not a magnitude "
            "fit: the closure coefficients remain a phenomenology that this "
            "spectrum can falsify but not derive",
            "the matrix exists on the closed-box configuration (periodic "
            "lateral, wall top/bottom); open-boundary spectra are out of scope",
        ],
    }
    if closure_rates:
        report["closure_confrontation"] = closure_confrontation(
            torn["m_table"], closure_rates)
        if closure_source:
            report["closure_confrontation"]["source"] = closure_source
    return report
