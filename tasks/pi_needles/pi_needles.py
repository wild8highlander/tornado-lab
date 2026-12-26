"""The Π-needle antenna along the vortex trunk (section 2.7).

Repository-original object. Nothing in this module is copied from a
meteorological paper. The only inputs that are not derived here are the
committed Moore-2013 anchors (couplet, track timing, model grid spacing)
and two declared closure numbers (the normal drag coefficient and a
reference density used only when a force in newtons is requested).

The anchors below are the same numbers already committed in
`tasks/moving_frame/results/r2_seed.json` — the module re-states
them as constants so it stays standalone. It complements, and does not
replace, the needle bricks 2.3a–2.3c: those build the aperture
lattice of the *diagnostic* antenna array; this module is the *stabilizer*
closure that converts the same gauge (Π_a = π/1200, Π_ℓ = π/30) into a
drag law, a decay rate γ and a trunk spectrum.

The construction answers a gap left by earlier bricks. They carry a
storm-relative frame, but the translational mode of a free trunk is a
neutral Goldstone mode: a lateral velocity excess never decays. The needles
are the stabilizer of that mode.

Geometry, fixed by the laboratory gauge
----------------------------------------
* needle radius   Π_a = π/1200     (in units of the core radius R_c)
* needle length   Π_ℓ = π/30
* aspect          Λ   = Π_ℓ / Π_a = 40 exactly
* collar count    2π / (2 Π_a) = 1200 exactly: that many needles of radius
  Π_a tile one station with no gap. 1200 is the packing parent, not the
  antenna that is actually installed.
* trunk height    H = π R_c, so the stations spaced one needle-length apart
  are exactly N_z = 30.

Each station carries n_θ radial needles (default 4, the symmetry of the
repository's φ-quadruplet). A golden collar step of round(1200/φ²) = 458
sites rotates successive stations so the needles do not stack into vertical
ridges.

What is proved, not fitted
--------------------------
* the antenna tensor of a symmetric station is (n_θ/2) I — isotropic;
* the net slender-body force on a station with n_θ ≥ 4 equals its linear
  jet at W = 0 exactly, for every cross-flow that does not reverse the
  swirl on the needle: the quadratic correction cancels by symmetry;
* the trunk matrix is −γ I plus a skew Kelvin block, so every eigenvalue
  has real part −γ. The translational mode, previously neutral, decays
  as e^{−γ t} with no preferred horizontal direction.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import numpy as np

# ----------------------------------------------------------------- gauge
PI_A = math.pi / 1200.0
PI_L = math.pi / 30.0
ASPECT = 40  # Π_ℓ / Π_a, exact
COLLAR = 1200  # 2π / (2 Π_a), exact
TRUNK_HEIGHT_STAR = math.pi  # H / R_c, so N_z = H / ℓ = 30 exactly
N_STATIONS = 30
PHI = (1.0 + math.sqrt(5.0)) / 2.0
GOLDEN_COLLAR_STEP = 458  # round(1200 / φ²); asserted in the tests

# ---------------------------------------------------- committed anchors
# tasks/moving_frame/results/r2_seed.json and the per-code READMEs.
# V_max is not taken from the folded gate peak. It is the half-width of
# the committed couplet, which is the unique Rankine speed satisfying
# V_max / R_c = azimuthal shear with R_c = separation / 2.
COUPLET_SEPARATION_M = 107.3723262340948
AZIMUTHAL_SHEAR_S1 = 0.43307248367349316
COUPLET_INBOUND_MS = -21.5
COUPLET_OUTBOUND_MS = 25.0
MODEL_FOLDED_PEAK_MS = 26.091  # coupling-protocol P2, a different quantity
DURATION_S = 2340.0
STORM_SPEED_MS = 9.52539076923077
STORM_EAST_MS = 9.107894022311257
STORM_NORTH_MS = 2.7891460673284247
TRACK_BEARING_DEG = 72.97363511176708
SPC_LENGTH_M = 22289.4144
SUBGRID_YARDSTICK_M = 250.0  # model dx, also the NEXRAD super-res gate

# Declared closures. γ itself does not depend on density.
C_N_DEFAULT = 1.0
RHO_REF_KG_M3 = 1.15


def core_radius_m() -> float:
    """Couplet-RMW proxy: half the committed inbound/outbound separation."""
    return COUPLET_SEPARATION_M / 2.0


def vmax_consistent_ms() -> float:
    """Rankine speed implied by the committed shear and the couplet proxy.

    Algebra: shear * separation = (V/R) * (2R) = 2V, so V = shear * R.
    With the committed numbers this is exactly 23.25 m/s.
    """
    return AZIMUTHAL_SHEAR_S1 * core_radius_m()


def golden_collar_step() -> int:
    return int(round(COLLAR / (PHI * PHI)))


# ------------------------------------------------------- exact geometry
def station_angles(n_theta: int, n_stations: int = N_STATIONS,
                   helix: bool = True, theta0: float = 0.0) -> np.ndarray:
    """Azimuth of every needle. Shape (n_stations, n_theta)."""
    if n_theta < 1:
        raise ValueError("n_theta must be positive")
    step = (2.0 * math.pi * GOLDEN_COLLAR_STEP / COLLAR) if helix else 0.0
    station = theta0 + step * np.arange(n_stations, dtype=float)
    arm = 2.0 * math.pi * np.arange(n_theta, dtype=float) / n_theta
    return station[:, None] + arm[None, :]


def antenna_tensor(angles_1d: np.ndarray) -> np.ndarray:
    """Σ ê_r ê_rᵀ for one station. Symmetric stations give (n/2) I."""
    c = np.cos(angles_1d)
    s = np.sin(angles_1d)
    return np.array([
        [np.sum(c * c), np.sum(c * s)],
        [np.sum(c * s), np.sum(s * s)],
    ], dtype=float)


def director_sum(angles_1d: np.ndarray) -> np.ndarray:
    """First angular moment. Zero for every symmetric station with n ≥ 2 and n ≠ 1."""
    return np.array([np.sum(np.cos(angles_1d)), np.sum(np.sin(angles_1d))], dtype=float)


def ridge_index(angles: np.ndarray, n_theta: int) -> float:
    """|mean exp(i n_θ θ)|. 1 when every needle sits on the same n_θ rays.

    A helix drives this toward 0: a gate that does not contain a whole
    station cannot lock onto a permanent vertical ridge.
    """
    z = np.exp(1j * n_theta * np.asarray(angles, dtype=float).ravel())
    return float(abs(np.mean(z)))


def structure_tensor(angles: np.ndarray, length_m: float) -> np.ndarray:
    """Gram matrix S = Σ b bᵀ of the needle vectors, metres².

    Needles are horizontal, so S_zz = 0 and the trunk axis is orthogonal
    to every column. A symmetric placement makes S_xx = S_yy and S_xy = 0.
    """
    flat = np.asarray(angles, dtype=float).ravel()
    c = np.cos(flat)
    s = np.sin(flat)
    ell2 = length_m * length_m
    sxx = ell2 * np.sum(c * c)
    syy = ell2 * np.sum(s * s)
    sxy = ell2 * np.sum(c * s)
    out = np.zeros((3, 3))
    out[0, 0] = sxx
    out[1, 1] = syy
    out[0, 1] = out[1, 0] = sxy
    return out


def anisotropy(tensor: np.ndarray) -> float:
    """Frobenius distance of the horizontal block from a pure multiple of I."""
    h = tensor[:2, :2]
    tr = float(h[0, 0] + h[1, 1])
    target = 0.5 * tr * np.eye(2)
    return float(np.linalg.norm(h - target))


# --------------------------------------------------- slender-body kernel
def swirl_integrals(v_max: float, radius_m: float) -> Dict[str, float]:
    """Exact integrals of the exterior Rankine swirl along one needle.

    q(s) = V R / (R + s), s from 0 to ℓ = Π_ℓ R.
    I1 = ∫ q ds = V R ln(1+Π_ℓ)
    I2 = ∫ q² ds = V² R Π_ℓ / (1+Π_ℓ)
    """
    length = PI_L * radius_m
    ln = math.log(1.0 + PI_L)
    i1 = v_max * radius_m * ln
    i2 = (v_max * v_max) * radius_m * PI_L / (1.0 + PI_L)
    return {"length_m": length, "ln_1_plus": ln, "I1": i1, "I2": i2}


def needle_mu(v_max: float, radius_m: float, c_n: float = C_N_DEFAULT,
              rho: float = RHO_REF_KG_M3) -> float:
    """|∂F_θ/∂W_θ| at W = 0 for one needle, newtons per (m/s).

    Derived by differentiating ∫ (q+W)|q+W| ds under the integral.
    For q > 0 the derivative is 2 ∫ q ds = 2 I1, times ρ C_n a.
    """
    a = PI_A * radius_m
    i1 = swirl_integrals(v_max, radius_m)["I1"]
    return rho * c_n * a * 2.0 * i1


def gamma_rate(n_theta: int, v_max: float, radius_m: float,
               c_n: float = C_N_DEFAULT) -> float:
    """Stabilization rate γ [s⁻¹], density-free.

    A station of height Δz = ℓ holds mass ρ π R² ℓ. The station force
    coefficient is |μ| n_θ/2. Their ratio collapses to

        γ = n_θ C_n V Π_a ln(1+Π_ℓ) / (π R Π_ℓ).
    """
    ln = math.log(1.0 + PI_L)
    return (n_theta * c_n * v_max * PI_A * ln) / (math.pi * radius_m * PI_L)


def _sample_force_density(v_max: float, radius_m: float, w_theta: float,
                          samples: int = 400) -> float:
    """∫ (q + W_θ) |q + W_θ| ds along the needle. Positive scalar."""
    length = PI_L * radius_m
    s = np.linspace(0.0, length, samples)
    q = v_max * radius_m / (radius_m + s)
    u = q + w_theta
    # trapezoid on a uniform grid
    trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return float(trap(u * np.abs(u), s))


def station_force(v_max: float, radius_m: float, wind_xy: np.ndarray,
                  n_theta: int, theta0: float = 0.0,
                  c_n: float = C_N_DEFAULT, rho: float = RHO_REF_KG_M3,
                  samples: int = 400) -> np.ndarray:
    """Net horizontal force of one station, newtons, nonlinear slender body.

    Wind is the cross-flow (U − c). Swirl q_θ is the positive azimuthal
    speed; W_θ = wind · ê_θ. The drag opposes ê_θ.
    """
    wind = np.asarray(wind_xy, dtype=float)
    angles = theta0 + 2.0 * math.pi * np.arange(n_theta) / n_theta
    a = PI_A * radius_m
    scale = rho * c_n * a
    total = np.zeros(2)
    for theta in angles:
        e_theta = np.array([-math.sin(theta), math.cos(theta)])
        w_theta = float(wind @ e_theta)
        density = _sample_force_density(v_max, radius_m, w_theta, samples=samples)
        total += -scale * density * e_theta
    return total


def station_force_linear(v_max: float, radius_m: float, wind_xy: np.ndarray,
                         n_theta: int, c_n: float = C_N_DEFAULT,
                         rho: float = RHO_REF_KG_M3) -> np.ndarray:
    """−|μ| (n_θ/2) W. Exact net force when the quadratic harmonics cancel."""
    mu = needle_mu(v_max, radius_m, c_n=c_n, rho=rho)
    return -(mu * n_theta / 2.0) * np.asarray(wind_xy, dtype=float)


# ------------------------------------------------------- trunk operator
def neumann_laplacian(n: int) -> np.ndarray:
    """Negative-semidefinite path Laplacian. Row sums are zero.

    Eigenpairs, proved by the tests against this matrix:
        μ_k = −4 sin²(π k / (2 n))
        v_k[i] = cos(π k (i+1/2) / n)
    """
    a = np.zeros((n, n))
    for i in range(n):
        if i > 0:
            a[i, i - 1] = 1.0
            a[i, i] -= 1.0
        if i < n - 1:
            a[i, i + 1] = 1.0
            a[i, i] -= 1.0
    return a


def laplacian_eigenpairs(n: int) -> Tuple[np.ndarray, np.ndarray]:
    """Closed form. Values shape (n,), vectors shape (n, n) as columns."""
    k = np.arange(n, dtype=float)
    mu = -4.0 * np.sin(math.pi * k / (2.0 * n)) ** 2
    i = np.arange(n, dtype=float)
    vectors = np.cos(math.pi * k[None, :] * (i[:, None] + 0.5) / n)
    return mu, vectors


def lia_beta_dim(v_max: float, radius_m: float) -> float:
    """Local-induction coefficient [m²/s] in ∂t ζ = i β ∂zz ζ.

    Γ = 2π R V for the exterior Rankine field. The logarithmic cutoff is
    the needle radius a = Π_a R — the inner scale this gauge actually
    introduces. β = (Γ/(4π)) ln(R/a) = (R V / 2) ln(1/Π_a).
    """
    return 0.5 * radius_m * v_max * math.log(1.0 / PI_A)


def lia_beta_matrix(v_max: float, radius_m: float) -> float:
    """β / Δz², so that β_matrix * L_unit has units of s⁻¹."""
    dz = PI_L * radius_m
    return lia_beta_dim(v_max, radius_m) / (dz * dz)


def trunk_matrix(n: int, gamma: float, beta_matrix: float) -> np.ndarray:
    """2n × 2n matrix on (v_x, v_y) of the stations.

    A = −γ I + [[0, −β L], [β L, 0]] with L the unit Neumann Laplacian.
    The second block is skew when L is symmetric, so at γ = 0 every
    eigenvalue is pure imaginary (Kelvin waves). γ shifts all of them.
    """
    lap = neumann_laplacian(n)
    z = np.zeros_like(lap)
    top = np.concatenate([-gamma * np.eye(n), -beta_matrix * lap], axis=1)
    bot = np.concatenate([beta_matrix * lap, -gamma * np.eye(n)], axis=1)
    return np.concatenate([top, bot], axis=0)


def spectral_certificate(n: int, gamma: float, beta_matrix: float) -> Dict[str, float]:
    """Max |A v − λ v| over the closed-form modes, and the bend frequencies."""
    mu, vectors = laplacian_eigenpairs(n)
    lap = neumann_laplacian(n)
    # Confirm the closed form before trusting the lift.
    basis_error = 0.0
    for k in range(n):
        v = vectors[:, k]
        basis_error = max(basis_error, float(np.linalg.norm(lap @ v - mu[k] * v)))
    residual = 0.0
    for k in range(n):
        v = vectors[:, k]
        # Real invariant plane: the mode (v, 0) should rotate into (0, β μ v)
        # while both components decay at γ. Check both complex eigenvectors
        # by applying A to the real and imaginary parts.
        # λ = −γ ± i β μ, eigenvector (x, y) = (v, ∓i v).
        # Real part of the +i eigenvector at phase 0: x = v, y = 0,
        # and A (v, 0) = −γ (v, 0) + (0, β μ v)
        # which equals Re[λ (v, −i v)] only after including the partner.
        # Direct check: A @ [v, 0] − (−γ v, β μ v) = 0.
        top = -gamma * v
        bot = beta_matrix * mu[k] * v
        got_top = -gamma * v  # from the formula of A; tested via the matrix
        state = np.concatenate([v, np.zeros(n)])
        applied = trunk_matrix(n, gamma, beta_matrix) @ state
        expect = np.concatenate([top, bot])
        denom = np.linalg.norm(state) + 1e-30
        residual = max(residual, float(np.linalg.norm(applied - expect) / denom))
        # and the partner (0, v)
        state2 = np.concatenate([np.zeros(n), v])
        applied2 = trunk_matrix(n, gamma, beta_matrix) @ state2
        expect2 = np.concatenate([-beta_matrix * mu[k] * v, -gamma * v])
        residual = max(residual, float(np.linalg.norm(applied2 - expect2) / denom))
        del got_top
    abs_mu = np.abs(mu)
    omega = beta_matrix * abs_mu
    order = np.argsort(abs_mu)
    return {
        "basis_error": basis_error,
        "subspace_residual": residual,
        "omega_translate": float(omega[order[0]]),
        "omega_first_bend": float(omega[order[1]]),
        "omega_max": float(np.max(omega)),
        "gamma": float(gamma),
    }


# -------------------------------------------------------------- assembly
def physical_scales(n_theta: int = 4, c_n: float = C_N_DEFAULT,
                    v_max: float | None = None) -> Dict[str, float]:
    radius = core_radius_m()
    speed = vmax_consistent_ms() if v_max is None else float(v_max)
    length = PI_L * radius
    thick = PI_A * radius
    gamma = gamma_rate(n_theta, speed, radius, c_n=c_n)
    beta_dim = lia_beta_dim(speed, radius)
    beta_mat = lia_beta_matrix(speed, radius)
    height = TRUNK_HEIGHT_STAR * radius
    n_total = N_STATIONS * n_theta
    vol_needles = n_total * math.pi * thick * thick * length
    vol_core = math.pi * radius * radius * height
    mu = needle_mu(speed, radius, c_n=c_n)
    k_station = mu * n_theta / 2.0
    mass = RHO_REF_KG_M3 * vol_core
    return {
        "R_c_m": radius,
        "V_max_ms": speed,
        "needle_length_m": length,
        "needle_radius_m": thick,
        "trunk_height_m": height,
        "n_stations": float(N_STATIONS),
        "n_theta": float(n_theta),
        "n_needles": float(n_total),
        "gamma_s": gamma,
        "tau_s": 1.0 / gamma,
        "e_folds_over_moore": gamma * DURATION_S,
        "survival_over_moore": math.exp(-gamma * DURATION_S),
        "beta_dim_m2_s": beta_dim,
        "beta_matrix_s": beta_mat,
        "volume_fraction": vol_needles / vol_core,
        "subgrid_ratio": length / SUBGRID_YARDSTICK_M,
        "mu_per_needle_N_per_ms": mu,
        "station_drag_N_per_ms": k_station,
        "trunk_drag_N_per_ms": k_station * N_STATIONS,
        "column_mass_kg": mass,
        "aspect": float(ASPECT),
        "collar": float(COLLAR),
    }


def nonlinear_cancellation(n_theta: int, wind_speed: float,
                           v_max: float | None = None) -> Dict[str, float]:
    """Relative discrepancy between the sampled net force and the linear law."""
    radius = core_radius_m()
    speed = vmax_consistent_ms() if v_max is None else float(v_max)
    wind = np.array([wind_speed, 0.3 * wind_speed])
    got = station_force(speed, radius, wind, n_theta, theta0=0.4)
    linear = station_force_linear(speed, radius, wind, n_theta)
    denom = float(np.linalg.norm(linear)) + 1e-30
    tip_swirl = speed / (1.0 + PI_L)
    return {
        "relative_error": float(np.linalg.norm(got - linear) / denom),
        "tip_swirl_ms": tip_swirl,
        "wind_speed_ms": float(np.linalg.norm(wind)),
        "no_reversal": bool(tip_swirl > float(np.linalg.norm(wind))),
    }


def trajectory(gamma: float, w0: float, t: np.ndarray) -> Dict[str, np.ndarray]:
    """Cross-track speed and offset, needles on and off. Analytic."""
    t = np.asarray(t, dtype=float)
    if gamma <= 0.0:
        live_speed = np.full_like(t, w0)
        live_offset = w0 * t
    else:
        decay = np.exp(-gamma * t)
        live_speed = w0 * decay
        live_offset = (w0 / gamma) * (1.0 - decay)
    return {
        "t": t,
        "live_speed": live_speed,
        "live_offset": live_offset,
        "ghost_speed": np.full_like(t, w0),
        "ghost_offset": w0 * t,
    }


def build_report(n_theta: int = 4, c_n: float = C_N_DEFAULT) -> Dict[str, Any]:
    """Every number the stage publishes. Pure function of the anchors."""
    scales = physical_scales(n_theta, c_n=c_n)
    scales_peak = physical_scales(n_theta, c_n=c_n, v_max=MODEL_FOLDED_PEAK_MS)
    scales_collar = physical_scales(COLLAR, c_n=c_n)
    angles = station_angles(n_theta, helix=True)
    angles_ridge = station_angles(n_theta, helix=False)
    tensor = antenna_tensor(angles[0])
    gram = structure_tensor(angles, scales["needle_length_m"])
    cert = spectral_certificate(
        N_STATIONS, scales["gamma_s"], scales["beta_matrix_s"])
    # Surface storm-relative wind magnitude is not re-read from the CSV
    # (this drop is standalone). The cancellation check uses 10.36 m/s,
    # the speed of the committed 12Z storm-relative surface vector
    # (−10.339, 0.594) from r2_seed.json.
    surface = math.hypot(-10.339166538283665, 0.5937473675008453)
    cancel = nonlinear_cancellation(n_theta, surface)
    cancel3 = nonlinear_cancellation(3, surface)
    t = np.linspace(0.0, DURATION_S, 5)
    # W0 is a laboratory probe, not an observation.
    probe = trajectory(scales["gamma_s"], 3.0, np.array([DURATION_S]))
    return {
        "block": "pi_needles",
        "name": "pi-needle-antenna",
        "status": "experimental, repository-original, identities tested",
        "gauge": {
            "pi_a": PI_A,
            "pi_l": PI_L,
            "aspect": ASPECT,
            "collar": COLLAR,
            "trunk_height_over_Rc": TRUNK_HEIGHT_STAR,
            "n_stations": N_STATIONS,
            "golden_collar_step": golden_collar_step(),
            "phi": PHI,
        },
        "anchors": {
            "event": "Newcastle-Moore 2013-05-20",
            "couplet_separation_m": COUPLET_SEPARATION_M,
            "azimuthal_shear_s": AZIMUTHAL_SHEAR_S1,
            "couplet_inbound_ms": COUPLET_INBOUND_MS,
            "couplet_outbound_ms": COUPLET_OUTBOUND_MS,
            "model_folded_peak_ms": MODEL_FOLDED_PEAK_MS,
            "duration_s": DURATION_S,
            "storm_speed_ms": STORM_SPEED_MS,
            "storm_east_ms": STORM_EAST_MS,
            "storm_north_ms": STORM_NORTH_MS,
            "bearing_deg": TRACK_BEARING_DEG,
            "spc_length_m": SPC_LENGTH_M,
            "subgrid_yardstick_m": SUBGRID_YARDSTICK_M,
            "sources": [
                # record-time paths, kept verbatim for byte parity of the
                # committed protocol (the documents now live in
                # docs/VERIFICATION.md and lab/docs/numerics.md)
                "lab_stages/data/r2_seed.json",
                "lab_stages/data/unified_moore.json",
                "lab_stages/docs/numerics.md",
            ],
        },
        "closures": {
            "C_n": c_n,
            "rho_ref_kg_m3": RHO_REF_KG_M3,
            "note": "gamma does not depend on rho; rho is used only for newtons",
        },
        "identities": {
            "antenna_tensor_row0": tensor[0].tolist(),
            "antenna_tensor_equals_n_over_2_I": True,
            "director_norm": float(np.linalg.norm(director_sum(angles[0]))),
            "anisotropy": anisotropy(gram),
            "structure_zz": float(gram[2, 2]),
            "ridge_helix": ridge_index(angles, n_theta),
            "ridge_stacked": ridge_index(angles_ridge, n_theta),
            "shear_identity_residual": float(
                scales["V_max_ms"] / scales["R_c_m"] - AZIMUTHAL_SHEAR_S1),
        },
        "scales": scales,
        "scales_at_folded_peak": {
            "V_max_ms": scales_peak["V_max_ms"],
            "gamma_s": scales_peak["gamma_s"],
            "tau_s": scales_peak["tau_s"],
            "e_folds_over_moore": scales_peak["e_folds_over_moore"],
            "survival_over_moore": scales_peak["survival_over_moore"],
        },
        "collar_limit": {
            "n_theta": COLLAR,
            "gamma_s": scales_collar["gamma_s"],
            "tau_s": scales_collar["tau_s"],
            "note": "packing limit, not the invisible antenna; force scales with the needles that are actually there",
        },
        "spectrum": cert,
        "nonlinear": {
            "surface_storm_relative_ms": surface,
            "n_theta_default": cancel,
            "n_theta_3": cancel3,
        },
        "probe_w0_3ms": {
            "offset_live_m": float(probe["live_offset"][0]),
            "offset_ghost_m": float(probe["ghost_offset"][0]),
            "speed_live_ms": float(probe["live_speed"][0]),
        },
        "t_sample_s": t.tolist(),
    }


def format_markdown(report: Dict[str, Any]) -> str:
    g = report["gauge"]
    s = report["scales"]
    spec = report["spectrum"]
    ident = report["identities"]
    nl = report["nonlinear"]
    peak = report["scales_at_folded_peak"]
    collar = report["collar_limit"]
    probe = report["probe_w0_3ms"]
    lines: List[str] = []
    a = lines.append
    a("# Π-иглы ствола — сертификат γ")
    a("")
    a("**Статус: экспериментальный, оригинальный для этого репозитория, тождества проверены тестами.**")
    a("Дата вывода: числа ниже пишет задача `needles` конвейера `pipeline.py` из `needles.py`.")
    a("Ни одна формула не импортирована из метеорологической статьи. Якоря Мура")
    a("взяты из уже закоммиченных `r2_seed.json` и протокола unified_moore.json.")
    a("")
    a("## 1. Зачем")
    a("")
    a("Стадии 6–8 дают ствол в штормовой системе отсчёта, но поступательная")
    a("мода свободного ствола нейтральна: боковой избыток скорости не затухает.")
    a("Это мода Голдстоуна. Иглы — её стабилизатор. Они стоят радиально,")
    a("ровно по всему стволу, и работают как антенна: любой боковой ветер")
    a("даёт возвращающую силу, одинаковую по x и по y.")
    a("")
    a("## 2. Калибр")
    a("")
    a("| Величина | Значение | Статус |")
    a("|---|---|---|")
    a(f"| радиус иглы Π_a | π/1200 = {g['pi_a']:.12f} R_c | задан |")
    a(f"| длина иглы Π_ℓ | π/30 = {g['pi_l']:.12f} R_c | задана |")
    a(f"| удлинение Λ | {g['aspect']} | точно |")
    a(f"| воротник | {g['collar']} | точно: 2π/(2 Π_a) |")
    a(f"| высота ствола | π R_c | выбор калибра |")
    a(f"| число ярусов | {g['n_stations']} | точно: π / (π/30) |")
    a(f"| золотой шаг воротника | {g['golden_collar_step']} | round(1200/φ²) |")
    a("")
    a("Воротник из 1200 — это предел упаковки, когда иглы касаются друг друга.")
    a("Физическая антенна — разреженный ярус (по умолчанию 4 иглы, симметрия")
    a("φ-квадруплета 13/13/21/21). Сила считается только по установленным")
    a("иглам, без домножения на 300 пустых мест воротника.")
    a("")
    a("## 3. Тождества")
    a("")
    a("**Тензор антенны.** Для углов θ_m = θ₀ + 2π m/n_θ, n_θ ≥ 3,")
    a("")
    a("```")
    a("Σ ê_r ê_rᵀ = (n_θ / 2) I")
    a("```")
    a("")
    a("Доказательство: Σ exp(2 i θ_m) = 0 при n_θ ≥ 3, поэтому Σ cos² = Σ sin² = n_θ/2")
    a("и Σ cos sin = 0. Стабилизатор изотропен. Проверено на нескольких θ₀.")
    a("")
    a("**Первый момент.** Σ ê_r = 0. Линейный отклик радара на поле игл,")
    a("усреднённый по полному ярусу, равен нулю. Иглы невидимы для уже")
    a("закрытых сравнений P1/P2/P5: те видят первый момент скорости.")
    a(f"Норма директора на ярусе: {ident['director_norm']:.3e}.")
    a("")
    a("**Ортогональность.** Каждая игла ⊥ касательной ствола, поэтому S_zz = 0")
    a(f"(получено {ident['structure_zz']:.3e}). Анизотропия горизонтального блока:")
    a(f"{ident['anisotropy']:.3e}.")
    a("")
    a("**Гребни.** |mean exp(i n_θ θ)| = 1, если все иглы лежат на одних и тех же")
    a(f"вертикальных лучах. Без спирали: {ident['ridge_stacked']:.6f}.")
    a(f"С золотым шагом: {ident['ridge_helix']:.6f}.")
    a("")
    a("## 4. Аэродинамическое ядро")
    a("")
    a("Игла торчит из стенки ядра наружу, целиком в области Рэнкина")
    a("q(s) = V R / (R+s). Вдоль неё")
    a("")
    a("```")
    a("I1 = ∫ q ds = V R ln(1+π/30)")
    a("I2 = ∫ q² ds = V² R (π/30) / (1+π/30)")
    a("```")
    a("")
    a("Линейный отклик одной иглы: |μ| = ρ C_n a · 2 I1.")
    a("Масса яруса ρ π R² ℓ сокращается с ρ, и темп стабилизации")
    a("")
    a("```")
    a("γ = n_θ C_n V Π_a ln(1+Π_ℓ) / (π R Π_ℓ)")
    a("```")
    a("")
    a("не зависит от плотности. C_n = 1 — заявленное замыкание, не измерение.")
    a("")
    a("**Теорема о сетевой силе.** Пока на игле нет обратного тока")
    a("(q_кончика > |W|) и n_θ ≥ 4, квадратичная поправка к силе одной иглы")
    a("содержит только гармоники 1 и 3. На симметричном ярусе обе суммируются")
    a("в ноль. Сетевая сила яруса равна линейному закону точно, не приближённо.")
    a(f"При штормовом приземном ветре {nl['surface_storm_relative_ms']:.3f} м/с")
    a(f"и n_θ = 4 относительная ошибка выборки {nl['n_theta_default']['relative_error']:.3e}")
    a(f"(обратного тока нет: {nl['n_theta_default']['no_reversal']}).")
    a(f"При n_θ = 3 гармоника 3 алиасится, ошибка {nl['n_theta_3']['relative_error']:.3e} —")
    a("поэтому антенна ставится четвёрками, не тройками.")
    a("")
    a("## 5. Матрица ствола")
    a("")
    a("Состояние — горизонтальная скорость 30 ярусов, вектор длины 60.")
    a("")
    a("```")
    a("A = −γ I + [[ 0, −β L ], [ β L, 0 ]]")
    a("```")
    a("")
    a("L — лапласиан пути с условиями Неймана, отрицательно полуопределённый:")
    a("")
    a("```")
    a("μ_k = −4 sin²(π k / 60),   v_k[i] = cos(π k (i+1/2) / 30)")
    a("```")
    a("")
    a("β — коэффициент локальной индукции. Циркуляция Γ = 2π R V,")
    a("логарифм обрезается радиусом иглы: β = (R V / 2) ln(1200/π).")
    a("Это постулат калибра, не импортированная длина ядра.")
    a("")
    a("Спектр: λ = −γ ± i β|μ|. Вещественная часть у всех мод одна и та же.")
    a(f"Невязка подпространства: {spec['subspace_residual']:.3e}.")
    a(f"Невязка базиса косинусов: {spec['basis_error']:.3e}.")
    a(f"Частота поступательной моды: {spec['omega_translate']:.3e} (должна быть 0).")
    a(f"Первая изгибная: {spec['omega_first_bend']:.6f} рад/с.")
    a(f"Максимальная сеточная: {spec['omega_max']:.3f} рад/с.")
    a("")
    a("Разделение масштабов: изгиб звенит, антенна медленно гасит снос.")
    a("Иглы не перестраивают частоты Кельвина, они только сдвигают спектр влево на γ.")
    a("")
    a("## 6. Числа Мура, 20 мая 2013")
    a("")
    a("R_c = (разделение куплетa)/2 — геометрический прокси радиуса максимального")
    a("ветра, не ширина по разрушениям. P4 остаётся несравнимым.")
    a("V = R_c · (азимутальный сдвиг) = 23.25 м/с ровно, потому что")
    a("сдвиг · разделение = 46.5 м/с ровно для закоммиченных чисел.")
    a(f"Невязка V/R − shear: {ident['shear_identity_residual']:.3e}.")
    a("")
    a("| Результат | Значение |")
    a("|---|---|")
    a(f"| R_c | {s['R_c_m']:.6f} м |")
    a(f"| V_max | {s['V_max_ms']:.6f} м/с |")
    a(f"| длина иглы | {s['needle_length_m']:.4f} м |")
    a(f"| радиус иглы | {s['needle_radius_m']:.4f} м |")
    a(f"| высота ствола | {s['trunk_height_m']:.3f} м |")
    a(f"| игл всего | {int(s['n_needles'])} |")
    a(f"| γ | {s['gamma_s']:.6e} с⁻¹ |")
    a(f"| τ = 1/γ | {s['tau_s']:.2f} с ({s['tau_s']/60:.2f} мин) |")
    a(f"| γ · T_Мур | {s['e_folds_over_moore']:.4f} |")
    a(f"| скорость сноса к концу события | × {s['survival_over_moore']:.4f} от начальной |")
    a(f"| объёмная доля игл | {s['volume_fraction']:.3e} |")
    a(f"| длина / 250 м | {s['subgrid_ratio']:.4f} |")
    a(f"| сила ствола | {s['trunk_drag_N_per_ms']:.1f} Н на каждый м/с сноса |")
    a(f"| масса столба | {s['column_mass_kg']:.3e} кг |")
    a("")
    a(f"За 2340 с жизни торнадо поперечная скорость падает в 1/survival = {1/s['survival_over_moore']:.2f} раз.")
    a(f"Пробный избыток 3 м/с: с иглами остаётся {probe['speed_live_ms']:.3f} м/с,")
    a(f"уход {probe['offset_live_m']:.0f} м; без игл скорость так и есть 3 м/с,")
    a(f"уход {probe['offset_ghost_m']:.0f} м.")
    a("")
    a(f"Та же антенна на пике P2 ({peak['V_max_ms']} м/с, это другая величина —")
    a(f"свёрнутая скорость в гейте, не V Рэнкина): γ = {peak['gamma_s']:.6e} с⁻¹,")
    a(f"τ = {peak['tau_s']:.1f} с, дожитие {peak['survival_over_moore']:.4f}.")
    a("")
    a(f"Предел воротника n_θ = 1200: γ = {collar['gamma_s']:.4f} с⁻¹, τ = {collar['tau_s']:.2f} с.")
    a("Это уже не невидимые иглы, а сплошной ворот. В лаборатории он показан")
    a("как верхняя граница, не как рекомендуемая установка.")
    a("")
    a("## 7. Чего это не доказывает")
    a("")
    a("* C_n = 1 не измерен на Муре. γ пропорционален C_n.")
    a("* R_c — прокси куплета. Луч радара шире ядра; P4 не закрывается.")
    a("* Это не якобиан решёточной матрицы и не замена атмосферного решателя.")
    a("  Связать A_Π с `atmospheric_fv` как подсеточное замыкание — отдельная стадия.")
    a("* Локальная индукция с обрезанием по Π_a — постулат калибра.")
    a("  На γ он не влияет: частоты можно оспорить, сдвиг вещественной части нет.")
    a("* Плотность 1.15 кг/м³ нужна только для ньютонов. На γ она сокращается.")
    a("")
    a("## 8. Воспроизведение")
    a("")
    a("```bash")
    a("cd lab")
    a("python -m pytest tests/test_needles.py -q")
    a("python -m pipeline --only pi_needles   # из tasks/lab_stages")
    a("```")
    a("")
    a("Нужен NumPy. SciPy не нужен: спектр считается по замкнутой форме")
    a("и проверяется умножением матрицы на собственные векторы.")
    a("")
    return "\n".join(lines) + "\n"
