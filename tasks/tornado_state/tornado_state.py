"""The tornado construction set — balanced tornado states on the lattice.

Purpose.  The laboratory so far *diagnoses* and *linearises* the repository's
tornado-capable dynamics (2.1-2.5).  This brick *constructs*: it builds a
full tornado state — rotation, gradient-wind pressure deficit, background
tracer — directly on the repository's own finite-volume lattice, balances it
against the repository's own RHS, and hands the state to the repaired 2.2
lattice matrix for linear analysis.  The deliverable is the mathematical
form: a tornado the lattice can hold, perturb and analyse.

What is derived vs designed
---------------------------
**Repository relations (no imports).**  The cyclostrophic identity
``dp/dr = rho * u_theta^2 / r`` is the radial component of the repository's
own momentum balance specialised to pure rotation; its closed-form integral
for the design profile is algebra.  The discrete pressure response operator
of the momentum rows is derived here from the repository's own face flux:
the face pressure of the central Rusanov part is the two-state average
``0.5 (p_L + p_R)`` while the shear-aware jump carries no pressure on the
momentum rows, so ``d(rhs_m)/d(p)`` is the wrap-periodic centred difference
on the lateral axes and the solver's wall-face one-sided rows on z.  The
holding force is the repository's own well-balancing trick
(``_hydrostatic_correction``) generalised from the resting state to the
tornado state.

**Design choices (documented, not hidden).**  The tangential profile
``u_max * (r/rc) * exp(-(r^2 - rc^2)/(2 rc^2))`` is a *design parameter* of
the construct — exactly like the needle constants and the seed
taper family.  Its consequences are derived identities: near the axis
``u_theta ~ sqrt(e) * u_max * r / rc``, so the core vorticity is
``2 sqrt(e) u_max / rc`` (solid-body limit; the original PDF's ``2 u_max / rc``
misses the ``sqrt(e)`` factor and is kept only as a comparison helper), the Stokes circulation
``Gamma(R) = 2 pi R u_theta(R)``, and the closed-form pressure deficit
``-0.5 e rho u_max^2 exp(-r^2/rc^2)``.

**Barotropic equilibrium and the stratification compromise.**  The
constructed state is depth-uniform (``u_theta(r)``, ``p'(r)`` with the
surface density): the vertical momentum rows then reduce to the already
well-balanced hydrostatic background *exactly* (a depth-uniform pressure
perturbation has zero response through the wall-flux structure), while the
radial balance carries the ``O(Delta rho / rho)`` stratification error aloft
(~15 % over the 3 km Moore column), which the depth-uniform least-squares
correction distributes.  A fully consistent stratified warm-core state
needs a density perturbation (``rho' = -(1/g) dz p'``) — a documented next
step, not part of this brick.

Scope: the closed-box lattice (periodic lateral, wall top/bottom) — the
same configuration the 2.2 matrix is exact on.
"""
from __future__ import annotations

import math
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


# ---------------------------------------------------------------------------
# design profile and its derived identities
# ---------------------------------------------------------------------------
def tangential_profile(r: np.ndarray, u_max: float, rc: float) -> np.ndarray:
    """Design tangential wind: ``u_max * (r/rc) * exp(-(r^2-rc^2)/(2 rc^2))``.

    Peaks at ``r = rc`` with value ``u_max``; zero on the axis (solid-body
    core limit ``omega -> 2 sqrt(e) u_max / rc``); exponentially decaying far
    field, so a vortex centred in the periodic box has no wrap-image
    interaction.
    """
    r = np.asarray(r, dtype=float)
    if rc <= 0.0 or u_max <= 0.0:
        raise ValueError("u_max and rc must be positive")
    return u_max * (r / rc) * np.exp(-(r * r - rc * rc) / (2.0 * rc * rc))


def pressure_deficit_profile(r: np.ndarray, rho: float, u_max: float,
                             rc: float) -> np.ndarray:
    """Closed-form cyclostrophic pressure deficit (far-field referenced).

    ``dp/dr = rho u_theta^2 / r`` with the design profile integrates to
    ``p'(r) = 0.5 rho u_max^2 e (1 - e^{-r^2/rc^2})`` (the square of the
    tangential wind carries ``e^{+1}`` after the shift), so referenced to
    the far field the deficit is ``-A exp(-r^2/rc^2)`` with
    ``A = 0.5 e rho u_max^2``.  Algebraic identity of the design profile,
    not an imported formula.
    """
    r = np.asarray(r, dtype=float)
    amp = 0.5 * float(np.e) * rho * u_max * u_max
    return -amp * np.exp(-r * r / (rc * rc))


def core_vorticity(u_max: float, rc: float) -> float:
    """Exact solid-body-core limit ``omega(0) = 2 sqrt(e) u_max / rc``.

    For the shifted profile the azimuthal wind near the axis is
    ``u_theta ~ sqrt(e) u_max r / rc`` because ``exp((r^2 - rc^2)/(2 rc^2))``
    evaluated at ``r -> 0`` contributes ``exp(1/2) = sqrt(e)``.  Curl then gives
    ``omega_z(0) = (1/r) d(r u_theta)/dr = 2 sqrt(e) u_max / rc``.
    """
    return 2.0 * math.sqrt(math.e) * u_max / rc


def core_vorticity_legacy(u_max: float, rc: float) -> float:
    """Original PDF formula ``2 u_max / rc`` without the sqrt(e) factor.

    Kept only for comparison in tests; do not use it as the identity.
    """
    return 2.0 * u_max / rc


def circulation_at(radius: float, u_max: float, rc: float) -> float:
    """Stokes circulation of the design profile at ``radius``.

    ``Gamma(R) = 2 pi R u_theta(R)`` — the direct identity, exact.
    """
    if radius <= 0.0:
        return 0.0
    u_t = tangential_profile(np.array([float(radius)]), u_max, rc)[0]
    return float(2.0 * np.pi * radius * u_t)


def azimuthal_velocity(sim: AtmosphericFiniteVolume, u_max: float,
                       rc: float) -> Tuple[np.ndarray, np.ndarray]:
    """Cell-centred azimuthal velocity of the design profile about x=y=0.

    Returns ``(vel, r)`` with ``vel`` of shape ``(3, nx, ny, nz)``; ``w = 0``
    and the tangential field is depth-uniform (barotropic equilibrium).
    """
    rr = np.sqrt(sim.X * sim.X + sim.Y * sim.Y)
    u_t = tangential_profile(rr, u_max, rc)
    safe = np.where(rr > 0.0, rr, 1.0)
    vel = np.zeros((3,) + rr.shape)
    vel[0] = -u_t * sim.Y / safe          # e_theta = (-y, x) / r
    vel[1] = u_t * sim.X / safe
    return vel, rr


# ---------------------------------------------------------------------------
# the discrete pressure-response operator of the momentum rows
# ---------------------------------------------------------------------------
def _periodic_centred_1d(n: int, h: float) -> sp.csr_matrix:
    """Lateral pressure-response rows on a periodic axis.

    ``rhs_m = G p`` with the centred face-pressure structure of the central
    Rusanov part: ``(G p)_i = (p_{i-1} - p_{i+1}) / (2h)`` — the negative
    centred gradient, wrap-periodic.
    """
    rows = np.arange(n)
    cols_lo = (np.arange(n) - 1) % n
    cols_hi = (np.arange(n) + 1) % n
    vals = np.full(n, 0.5 / h)
    rows = np.concatenate([rows, rows])
    cols = np.concatenate([cols_lo, cols_hi])
    vals = np.concatenate([vals, -vals])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))


def _wall_rows_1d(n: int, h: float) -> sp.csr_matrix:
    """Vertical pressure-response rows (wall fluxes carry the adjacent-cell pressure).

    Interior rows are the centred difference; the bottom cell responds
    ``+0.5 (p_0 - p_1)/dz`` and the top cell ``-0.5 (p_{n-1} - p_{n-2})/dz``
    (wall-normal momentum row, read off ``[0, 0, 0, p, 0]``).
    """
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    for i in range(1, n - 1):
        rows += [i, i]
        cols += [i - 1, i + 1]
        vals += [0.5 / h, -0.5 / h]
    rows += [0, 0, n - 1, n - 1]
    cols += [0, 1, n - 1, n - 2]
    vals += [0.5 / h, -0.5 / h, -0.5 / h, 0.5 / h]
    return sp.csr_matrix((np.asarray(vals), (np.asarray(rows), np.asarray(cols))),
                         shape=(n, n))


def pressure_response_operator(sim: AtmosphericFiniteVolume) -> sp.csr_matrix:
    """The exact ``d(rhs_momentum)/d(p)`` operator on the lattice.

    Block rows (u, v, w-momentum), each assembled Kronecker-wise from the
    per-axis response matrices above with the C-order (nx, ny, nz) layout.
    Derived from the repository's own flux structure: the momentum rows of
    the shear-aware Rusanov flux carry the face pressure ``0.5 (p_L + p_R)``
    in their central part and no pressure in their jump part, and the wall
    flux ``[0, 0, 0, p, 0]`` carries the adjacent-cell pressure.
    """
    nx = int(sim.config["nx"])
    ny = int(sim.config["ny"])
    nz = int(sim.config["nz"])
    dx, dy, dz = sim.spacing
    gx = _periodic_centred_1d(nx, dx)
    gy = _periodic_centred_1d(ny, dy)
    gz = _wall_rows_1d(nz, dz)

    def embed(op: sp.csr_matrix, axis: int) -> sp.csr_matrix:
        before = {0: 1, 1: nx, 2: nx * ny}[axis]
        after = {0: ny * nz, 1: nz, 2: 1}[axis]
        return sp.kron(sp.identity(before, format="csr"),
                       sp.kron(op, sp.identity(after, format="csr")),
                       format="csr")

    return sp.vstack([embed(gx, 0), embed(gy, 1), embed(gz, 2)],
                     format="csr").tocsr()


def _gauge_solve(mat: sp.csr_matrix, b: np.ndarray) -> np.ndarray:
    """Solve ``mat x = b`` (SPD, constant nullspace) with the mean gauge."""
    b = np.asarray(b, dtype=float).ravel().copy()
    b -= b.mean()
    red = mat[1:, 1:].tocsc()
    x = np.zeros(mat.shape[0])
    x[1:] = spla.spsolve(red, b[1:])
    x -= x.mean()
    return x


# ---------------------------------------------------------------------------
# state construction and balancing
# ---------------------------------------------------------------------------
def _row_norms(sim: AtmosphericFiniteVolume, q: np.ndarray) -> Dict[str, float]:
    r = sim.rhs(q)
    out = {"mass_rms": float(np.sqrt(np.mean(r[0] ** 2))),
           "u_momentum_rms": float(np.sqrt(np.mean(r[1] ** 2))),
           "v_momentum_rms": float(np.sqrt(np.mean(r[2] ** 2))),
           "w_momentum_rms": float(np.sqrt(np.mean(r[3] ** 2))),
           "energy_rms": float(np.sqrt(np.mean(r[4] ** 2))),
           "momentum_rms": float(np.sqrt(np.mean(r[1:4] ** 2)))}
    if getattr(sim, "moisture_enabled", False) and sim.w_v is not None:
        rho, u, p, T = sim.primitive(q)
        out["tracer_rms"] = float(np.sqrt(np.mean(sim._tracer_rhs(u) ** 2)))
    return out


def build_tornado_state(sim: AtmosphericFiniteVolume, u_max: float = 30.0,
                        rc: float = 600.0, corrections: int = 2
                        ) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Construct and balance a tornado state on the repository lattice.

    1. **Design state**: laterally uniform background density (the observed
       sounding's virtual-temperature profile), the barotropic azimuthal
       design wind, and the closed-form cyclostrophic pressure deficit
       referenced to the far field, scaled with the surface density.
    2. **Discrete balance**: iterate the exact pressure-response operator
       ``G`` in gauge'd least squares, ``G^T G dp = G^T R_h`` with ``R_h``
       the current momentum residual of the repository's own ``rhs`` — the
       discrete gradient-wind balance.  Corrections are constrained
       depth-uniform, which preserves the exact vertical balance of the
       well-balanced background.

    Returns ``(q, meta)``: the state, the per-row residual history (before /
    after), the solenoidal remainder and the derived vortex metrics.  The
    tracer state (moist branch) is the laterally uniform background field;
    its residual is the same azimuthal truncation and is reported.
    """
    if int(sim.config["nx"]) < 8:
        raise ValueError("the tornado state needs at least an 8^3 lattice")
    rho0 = np.array(sim.rho_bg3, copy=True)
    p0 = np.array(sim.p_bg3, copy=True)
    vel, rr = azimuthal_velocity(sim, u_max, rc)
    rho_surf = float(rho0[:, :, 0].mean())
    # the deficit is depth-uniform: closed form on the 2-D radius, broadcast
    p_prof = pressure_deficit_profile(rr[:, :, 0], rho_surf, u_max, rc)
    p_pert = np.broadcast_to(p_prof[:, :, None], rr.shape).copy()

    G = pressure_response_operator(sim)
    GtG = (G.T @ G).tocsr()
    history: List[Dict[str, float]] = []
    q = sim._conservative(rho0, vel, p0 + p_pert)
    for _ in range(max(0, int(corrections))):
        history.append(_row_norms(sim, q))
        R = sim.rhs(q)
        Rh = R[1:4].reshape(3, -1)
        # R_new = R + G dp = 0  ->  G dp = -R  (least squares, gauge'd)
        dp = _gauge_solve(GtG, -(G.T @ Rh.reshape(-1)))
        dp3 = dp.reshape(rr.shape)
        p_pert += np.broadcast_to(dp3.mean(axis=2)[:, :, None], rr.shape)
        q = sim._conservative(rho0, vel, p0 + p_pert)
    history.append(_row_norms(sim, q))

    # derived vortex metrics (identities evaluated on the lattice)
    rho_f, u_f, p_f, T_f = sim.primitive(q)
    from operators import MatrixOperators
    ops = MatrixOperators(sim.config)
    wz = ops.curl_cell(u_f[0], u_f[1], u_f[2])[2]
    speed = np.sqrt(u_f[0] ** 2 + u_f[1] ** 2)
    meta: Dict[str, Any] = {
        "u_max_design_ms": float(u_max),
        "core_radius_design_m": float(rc),
        "core_vorticity_identity_s1": core_vorticity(u_max, rc),
        "tangential_max_ms": float(np.max(speed)),
        "vorticity_max_s1": float(np.max(np.abs(wz))),
        "pressure_deficit_center_pa": float(p_pert.min()),
        "pressure_deficit_identity_pa": float(
            pressure_deficit_profile(np.array([0.0]), rho_surf, u_max, rc)[0]),
        "circulation_1km_m2_s": circulation_at(1000.0, u_max, rc),
        "residual_history": history,
        "residual_before": history[0],
        "residual_after": history[-1],
        "grid": [int(sim.config["nx"]), int(sim.config["ny"]), int(sim.config["nz"])],
        "spacing_m": [float(sim.dx), float(sim.dy), float(sim.dz)],
        "barotropic": True,
        "depth_uniform_correction": True,
    }
    return q, meta


def build_warm_core_state(sim: AtmosphericFiniteVolume, u_max: float = 30.0,
                          rc: float = 600.0, decay_m: float = 5000.0) -> np.ndarray:
    """T1: hydrostatic vortex with an imposed e-folding depth for squared wind.

    At fixed radius the pressure deficit scales with background density
    and squared wind. The wall operator already includes the minus sign
    in -D_z. No holding force or pressure correction is applied.
    """
    if not np.isfinite(decay_m) or decay_m <= 0:
        raise ValueError("decay_m must be finite and positive")
    vel, r = azimuthal_velocity(sim, u_max, rc)
    taper = np.exp(-(sim.z - sim.z[0]) / decay_m)
    vel *= np.sqrt(taper)
    dp = pressure_deficit_profile(r, 1.0, u_max, rc) * sim.rho_bg3 * taper
    nz = sim.z.size
    minus_dz = _wall_rows_1d(nz, sim.dz)
    drho = (minus_dz @ dp.reshape(-1, nz).T).T.reshape(dp.shape) / sim.config["gravity_m_s2"]
    rho, p = sim.rho_bg3 + drho, sim.p_bg3 + dp
    if not (np.all(rho > 0) and np.all(p > 0)):
        raise ValueError("warm-core parameters require non-positive density or pressure")
    return sim._conservative(rho, vel, p)


def _balance_profile(sim: AtmosphericFiniteVolume, q: np.ndarray, rc: float) -> dict:
    """Compare analytic and centred radial pressure gradients to actual rho v²/r."""
    rho, u, p, temp = sim.primitive(q)
    r = np.hypot(sim.X, sim.Y)
    safe = np.where(r > 0, r, 1.0)
    target = rho * (u[0]**2 + u[1]**2) / safe
    dp = p - sim.p_bg3
    analytic = -2 * r * dp / rc**2  # Gaussian design states only
    px, py = np.gradient(dp, sim.dx, sim.dy, axis=(0, 1))
    centred = (sim.X * px + sim.Y * py) / safe
    mask = (r[:, :, 0] > 0) & (r[:, :, 0] <= 2 * rc)
    mask[[0, -1], :] = False
    mask[:, [0, -1]] = False
    if not mask.any():
        raise ValueError("no interior cells resolve the vortex")

    def relative(gradient):
        return (np.linalg.norm((gradient - target)[mask], axis=0)
                / np.linalg.norm(target[mask], axis=0)).tolist()

    w_rhs = sim.rhs(q)[3]
    axis = np.unravel_index(r[:, :, 0].argmin(), mask.shape)
    return {"radial_relative_l2": relative(analytic),
            "radial_centred_relative_l2": relative(centred),
            "core_delta_T_K": (temp[axis] - sim.p_bg / (sim.R * sim.rho_bg)).tolist(),
            "w_momentum_max_abs_n_m3": float(np.max(np.abs(w_rhs))),
            "w_momentum_rms_n_m3": float(np.sqrt(np.mean(w_rhs**2)))}


def warm_core_comparison(sim: AtmosphericFiniteVolume, u_max: float, rc: float,
                         decay_m: float = 5000.0) -> dict:
    """Compare both Gaussian designs before any least-squares correction."""
    control, _ = build_tornado_state(sim, u_max, rc, corrections=0)
    warm = build_warm_core_state(sim, u_max, rc, decay_m)
    return {"grid": list(control.shape[1:]), "z_m": sim.z.tolist(),
            "u_max_base_ms": u_max, "rc_m": rc, "squared_wind_decay_m": decay_m,
            "metric": "L2(dp/dr - rho*v_theta^2/r) / L2(rho*v_theta^2/r), interior 0<r<=2rc",
            "gradient": "Gaussian analytic; centred uses projected horizontal differences",
            "corrections": 0, "holding": False,
            "barotropic": _balance_profile(sim, control, rc),
            "warm_core": _balance_profile(sim, warm, rc)}


# ---------------------------------------------------------------------------
# holding, stepping and linear analysis
# ---------------------------------------------------------------------------
def holding_force(sim: AtmosphericFiniteVolume, q: np.ndarray) -> np.ndarray:
    """The exact holding force ``C = -rhs(q)`` of the balanced state.

    The repository's own well-balancing trick generalised: the resting
    atmosphere is held by ``_hydrostatic_correction``; the tornado state is
    held by the residual of its own balance.  With ``C`` the state is an
    exact fixed point of ``rhs + C`` — the lattice holds the tornado — and
    perturbation dynamics around it are the tornado's own.  ``C`` is
    truncation-level by construction and vanishes under grid refinement.
    """
    return -np.array(sim.rhs(q), dtype=float)


def holding_force_tracer(sim: AtmosphericFiniteVolume,
                         q: np.ndarray) -> Optional[np.ndarray]:
    """The exact tracer holding force ``-tracer_rhs`` (moist branch only)."""
    if not (getattr(sim, "moisture_enabled", False) and sim.w_v is not None):
        return None
    rho, u, p, T = sim.primitive(q)
    return -np.array(sim._tracer_rhs(u), dtype=float)


def step_held(sim: AtmosphericFiniteVolume, q: np.ndarray,
              w_v: Optional[np.ndarray], force: np.ndarray,
              force_tracer: Optional[np.ndarray], dt: float
              ) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """One Heun (RK2) step of the held system around the balanced state.

    The balanced state is an exact fixed point of ``rhs + C`` (and of the
    held tracer equation), so an unperturbed state stays bit-for-bit put and
    perturbation dynamics evolve around the tornado.
    """
    if w_v is not None:
        sim.w_v = w_v
        k1q = sim.rhs(q) + force
        rho, u, p, T = sim.primitive(q)
        k1v = sim._tracer_rhs(u) + force_tracer
        q1 = q + dt * k1q
        sim.primitive(q1)
        w1 = w_v + dt * k1v
        sim.w_v = w1
        k2q = sim.rhs(q1) + force
        rho, u, p, T = sim.primitive(q1)
        k2v = sim._tracer_rhs(u) + force_tracer
        qn = 0.5 * (q + q1 + dt * k2q)
        sim.primitive(qn)
        wv_n = 0.5 * (w_v + w1 + dt * k2v)
        sim.w_v = w_v
        return qn, wv_n
    k1 = sim.rhs(q) + force
    q1 = q + dt * k1
    sim.primitive(q1)
    k2 = sim.rhs(q1) + force
    qn = 0.5 * (q + q1 + dt * k2)
    sim.primitive(qn)
    return qn, None


# ---------------------------------------------------------------------------
# residual decomposition: central dynamics vs Rusanov jump dissipation
# ---------------------------------------------------------------------------
def residual_decomposition(sim: AtmosphericFiniteVolume,
                           q: np.ndarray) -> Dict[str, float]:
    """Split the momentum residual into the two face-flux pieces.

    The repository's face flux is ``0.5 (f_L + f_R) - 0.5 a jump``; this
    helper diverges the pieces separately (same padding, same wall override
    as ``rhs``).  Neither piece is a consistent operator on its own: at a
    resolved vortex both are first-order in ``dx`` and largely cancel in the
    sum.  The decomposition documents the scheme's numerical-viscosity scale
    (``nu ~ 0.5 a dx``) against the physical forcing — the reason a discrete
    gradient-wind balance cannot be closed by a pressure field alone and the
    exact holding force is needed.
    """
    def face_divergence(qp, with_dissipation):
        out = np.zeros_like(qp)
        for axis, h in enumerate(sim.spacing):
            pad = sim._pad_axis(qp, axis)
            left = np.take(pad, range(pad.shape[axis + 1] - 1), axis=axis + 1)
            right = np.take(pad, range(1, pad.shape[axis + 1]), axis=axis + 1)
            qbp = sim._pad_axis(sim.q_ambient, axis)
            qbl = np.take(qbp, range(qbp.shape[axis + 1] - 1), axis=axis + 1)
            qbr = np.take(qbp, range(1, qbp.shape[axis + 1]), axis=axis + 1)
            rl, ul, pl, _ = sim.primitive(left)
            rrn, ur, pr, _ = sim.primitive(right)
            unl = ul[axis]; unr = ur[axis]
            fl = np.empty((5,) + left.shape[1:]); fr = np.empty((5,) + left.shape[1:])
            fl[0] = rl * unl; fr[0] = rrn * unr
            for i in range(3):
                fl[i + 1] = rl * ul[i] * unl + (pl if i == axis else 0.0)
                fr[i + 1] = rrn * ur[i] * unr + (pr if i == axis else 0.0)
            fl[4] = (left[4] + pl) * unl
            fr[4] = (right[4] + pr) * unr
            face = 0.5 * (fl + fr)
            if with_dissipation:
                cl = np.sqrt(sim.gamma * pl / rl)
                cr = np.sqrt(sim.gamma * pr / rrn)
                a = np.maximum(np.abs(unl) + cl, np.abs(unr) + cr)
                jump = (right - left) - (qbr - qbl)
                ia = axis + 1
                for jb in range(1, 4):
                    if jb != ia:
                        jump[jb] = 0.0
                jump[4] = ((pr - pl) - (qbr[4] - qbl[4])) / (sim.gamma - 1.0) \
                    + 0.5 * (rrn * unr * unr - rl * unl * unl)
                face = face - 0.5 * a[None, ...] * jump
            if axis == 2:
                face[:, :, :, 0] = 0.0
                face[3, :, :, 0] = sim.primitive(np.take(qp, 0, axis=3))[2]
                face[:, :, :, -1] = 0.0
                face[3, :, :, -1] = sim.primitive(np.take(qp, -1, axis=3))[2]
            lo = np.take(face, range(face.shape[axis + 1] - 1), axis=axis + 1)
            hi = np.take(face, range(1, face.shape[axis + 1]), axis=axis + 1)
            out -= (hi - lo) / h
        return out

    central = face_divergence(q, with_dissipation=False)[1:4]
    full = np.array(sim.rhs(q), dtype=float)[1:4]
    diss = full - central
    return {"central_momentum_rms": float(np.sqrt(np.mean(central ** 2))),
            "dissipation_momentum_rms": float(np.sqrt(np.mean(diss ** 2))),
            "full_momentum_rms": float(np.sqrt(np.mean(full ** 2)))}


# ---------------------------------------------------------------------------
# surface heat flux: the convective driving knob (brick 2.6b)
# ---------------------------------------------------------------------------
class SurfaceHeatedAtmosphere(object):
    """Mixin: prescribed surface heat flux on the bottom wall.

    The repository's Fourier closure already exists (``split_conductivity``
    and ``_conduction_divergence``); the wall faces are currently adiabatic
    (``pad[:, :, 0] = 0``).  This mixin replaces the zero with a prescribed
    surface heat flux ``F`` [W m^-2, the same SI quantity the Fourier
    closure transports] — a boundary-condition *choice* of the scenario,
    exactly like the moving-wall velocity, not a new formula.  The energy
    source in the bottom cell is ``+F/dz`` [W m^-3], so the rest state
    heats at the exact rate ``dE/dt = F/dz`` and ``dT/dt = F / (rho cv dz)``
    — tested.  With ``F = 0`` the parent behaviour is bit-for-bit unchanged.
    The 2.2 conduction Jacobian is unaffected: ``F`` is prescribed, not a
    state function.
    """

    surface_heat_flux_w_m2: float = 0.0

    def _conduction_divergence(self, T, kappa, gradT=None):
        total = super()._conduction_divergence(T, kappa, gradT)
        flux = float(getattr(self, "surface_heat_flux_w_m2", 0.0))
        if flux != 0.0:
            total = np.array(total, copy=True)
            total[:, :, 0] += flux / self.dz
        return total


def linear_growth_bound(sim: AtmosphericFiniteVolume, q: np.ndarray,
                        k: int = 6) -> Dict[str, Any]:
    """Linear growth rates at the tornado state (spectral abscissa).

    Uses the repaired 2.2 lattice matrix ``A(q)``: the largest real parts of
    the eigenvalues of ``A`` are the growth rates ``d|dq|/dt`` of the normal
    modes ``exp(tA)`` — the tornado's linear stability statement in the
    lattice, independent of any norm choice.  The matrix 2.2 exists
    precisely so this quantity is computable.  Transient (non-normal)
    growth is not captured and is not claimed.  The assembled state is
    restored afterwards; the caller's ``sim`` is not left mutated.
    """
    q_prev = np.array(sim.q, dtype=float)
    sim.q = np.array(q, dtype=float)
    try:
        A = LatticeMatrix(sim).assemble()
    finally:
        sim.q = q_prev
    k_eff = min(int(k), A.shape[0] - 2)
    vals = spla.eigs(A, k=k_eff, which="LR", return_eigenvectors=False)
    vals = np.sort(vals.real)[::-1]
    return {"growth_rate_max_s1": float(vals[0]),
            "growth_rates_top": [float(v) for v in vals],
            "matrix_shape": list(A.shape),
            "matrix_nnz": int(A.nnz)}
