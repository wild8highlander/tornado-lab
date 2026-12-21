"""Independent, reproducible point-vortex calculations for phi research.

This module is new research code written for the bundle.  It does not execute
or import the upstream L17 program.  The calculations use the standard
Kirchhoff velocity convention and state every geometric and unit convention.

Historical source convention note
---------------------------------
The historical `reference/phi_monograph_extract.txt` was an older/different text
representation: its equations (2)-(3) contain signs and an additional 1/Gamma_i
that were not consistent with the corrected DOCX editions.  The historical DOCX
files and `monograph/REPAIR_LOG.md` used the standard form

  v_i = sum_j Gamma_j/(2*pi*max(r_ij^2,delta^2)) * (-dy, dx),

with no division by Gamma_i.  The default below is that standard form.
`literal_monograph=True` is retained only to reproduce the older extract's
literal equation (3), not to endorse it as the corrected monograph convention.
The audit report records this source discrepancy explicitly.  Historical source
files are not included in the new archive scope.
"""
from __future__ import annotations

import math
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0
RANKINE_DELTA2 = 0.05

# Table 2 of the supplied monograph extract / upstream L17 configuration table.
# (Gamma_A, Gamma_B, Gamma_C, Gamma_D), printed epsilon, subset.
PHI_TABLE2: Tuple[Tuple[Tuple[int, int, int, int], float, str], ...] = (
    ((89, 144, 144, 233), 1.0e-5, "A"),
    ((55, 89, 89, 144), 1.0e-5, "A"),
    ((89, 89, 144, 144), 3.0e-5, "A"),
    ((34, 55, 55, 89), 3.0e-5, "A"),
    ((21, 34, 34, 55), 9.0e-5, "A"),
    ((13, 21, 21, 34), 2.4e-4, "B"),
    ((34, 34, 55, 55), 2.4e-4, "B"),
    ((8, 13, 13, 21), 6.3e-4, "B"),
    ((21, 21, 34, 34), 6.3e-4, "B"),
    ((8, 8, 13, 13), 4.3e-3, "C"),
)


def rectangular_positions(r1: float, r2: float) -> np.ndarray:
    """A(-R1/2,0), B(R1/2,0), C(-R1/2,R2), D(R1/2,R2)."""
    return np.array(
        [[-r1 / 2.0, 0.0], [r1 / 2.0, 0.0],
         [-r1 / 2.0, r2], [r1 / 2.0, r2]], dtype=float
    )


def induced_velocities(
    positions: Sequence[Sequence[float]],
    circulations: Sequence[float],
    delta2: float = RANKINE_DELTA2,
    literal_monograph: bool = False,
) -> np.ndarray:
    """Return induced velocity for each point vortex.

    Default (standard Kirchhoff/L17 convention):
      v_i = sum_j Gamma_j/(2*pi*max(r_ij^2,delta^2)) * (-dy, dx).
    If literal_monograph=True, the whole sum is additionally divided by Gamma_i,
    following the printed equation (3) in the supplied text extract.
    """
    p = np.asarray(positions, dtype=float)
    g = np.asarray(circulations, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) != len(g):
        raise ValueError("positions and circulations must have matching Nx2/N shapes")
    if literal_monograph and np.any(g == 0):
        raise ValueError("zero circulation is not defined in the literal convention")
    velocity = np.zeros_like(p)
    for i in range(len(p)):
        for j in range(len(p)):
            if i == j:
                continue
            dx, dy = p[i] - p[j]
            r2 = max(float(dx * dx + dy * dy), float(delta2))
            coefficient = g[j] / (2.0 * math.pi * r2)
            if literal_monograph:
                coefficient /= g[i]
            velocity[i, 0] += -coefficient * dy
            velocity[i, 1] += coefficient * dx
    return velocity


def rectangle_velocities(
    r1: float, r2: float, gamma: Sequence[float], delta2: float = RANKINE_DELTA2
) -> np.ndarray:
    return induced_velocities(rectangular_positions(r1, r2), gamma, delta2)


def rankine_scales(r1: float, r2: float, delta2: float = RANKINE_DELTA2) -> Tuple[float, float, float]:
    return (
        max(r1 * r1, delta2),
        max(r2 * r2, delta2),
        max(r1 * r1 + r2 * r2, delta2),
    )


def zero_drift_direct(
    r1: float, r2: float, gamma: Sequence[float], s: float,
    delta2: float = RANKINE_DELTA2,
) -> Tuple[float, float]:
    """Residuals F_B=v_B-s*u_B and F_A=v_A+s*u_A (equation (5))."""
    velocity = rectangle_velocities(r1, r2, gamma, delta2)
    ua, va = velocity[0]
    ub, vb = velocity[1]
    return float(vb - s * ub), float(va + s * ua)


def zero_drift_reduced(
    r1: float, r2: float, gamma: Sequence[float], delta2: float = RANKINE_DELTA2
) -> float:
    """Reduced algebraic zero-drift condition (5')."""
    ga, gb, gc, gd = (float(x) for x in gamma)
    m1, m2, mm = rankine_scales(r1, r2, delta2)
    return float(
        (gb * gc - ga * gd) * m2
        + (gb * gd - ga * gc) * mm
        + (gd * gd - gc * gc) * m1
    )


def cassini_certificate(gamma: Sequence[float]) -> Dict[str, Any]:
    """Algebraic no-solution certificate for a consecutive-Fibonacci abc row.

    For (a,b,b,c) with c=a+b, the reduced equation has coefficients
    (b^2-a*c, b^2, c^2-b^2).  If the first coefficient is -1, positivity of
    m_M and m_M>=m_2 gives a strictly positive lower bound; if it is +1, all
    terms are positive.  This is a certificate for the stated algebra, not a
    claim that the monograph's attractor hypothesis has been proved.
    """
    ga, gb, gc, gd = (float(x) for x in gamma)
    # Mathematical notation in the docstring is (a,b,b,c) = (ga,gb,gc,gd),
    # with gd=ga+gb.  Keep the code names explicit to avoid c/d ambiguity.
    if not (math.isclose(gb, gc) and math.isclose(gd, ga + gb)):
        raise ValueError("expected (a,b,b,c) with c=a+b")
    c2, cm, c1 = cassini_coefficients(gamma)
    if not math.isclose(c2, gb * gb - ga * gd, abs_tol=1e-12):
        raise ValueError("unexpected Cassini coefficient")
    if abs(abs(c2) - 1.0) > 1e-12 or not math.isclose(cm, gb * gb, abs_tol=1e-12):
        raise ValueError("row is not a consecutive-Fibonacci abc configuration")
    if c2 > 0:
        bound_expression = "C2*m2 + b^2*mM + (c^2-b^2)*m1 > 0"
        sign = "positive"
    else:
        # -m2 + b^2*mM + C1*m1 >= (b^2-1)*mM + C1*m1 > 0.
        bound_expression = "(b^2-1)*mM + (c^2-b^2)*m1 > 0"
        sign = "negative_first_coefficient"
    return {
        "G": list(gamma), "C2": c2, "CM": cm, "C1": c1,
        "cassini": c2, "sign_case": sign, "positive_lower_bound": bound_expression,
        "no_zero_drift_for_positive_scales": True,
    }


def zero_drift_identity(
    r1: float, r2: float, gamma: Sequence[float], delta2: float = RANKINE_DELTA2
) -> Dict[str, float]:
    """Check the algebraic identity between direct and reduced drift conditions.

    v_A*u_B + v_B*u_A =
      -R1*R2*reduced / ((2*pi)^2*m1*m2*mM).
    """
    velocity = rectangle_velocities(r1, r2, gamma, delta2)
    ua, va = velocity[0]
    ub, vb = velocity[1]
    m1, m2, mm = rankine_scales(r1, r2, delta2)
    reduced = zero_drift_reduced(r1, r2, gamma, delta2)
    direct = float(va * ub + vb * ua)
    expected = float(-r1 * r2 * reduced / ((2.0 * math.pi) ** 2 * m1 * m2 * mm))
    denominator = abs(float(va * ub)) + abs(float(vb * ua)) + abs(expected)
    relative = abs(direct - expected) / denominator if denominator > 0 else 0.0
    return {"direct": direct, "expected": expected, "relative_residual": relative}


def cassini_coefficients(gamma: Sequence[float]) -> Tuple[float, float, float]:
    ga, gb, gc, gd = (float(x) for x in gamma)
    return gb * gc - ga * gd, gb * gd - ga * gc, gd * gd - gc * gc


def symmetric_family_residual(
    gamma: Sequence[float], t_values: Iterable[float], delta2: float = RANKINE_DELTA2
) -> float:
    """Normalized direct residual on the a*a*b*b phi-geometry family."""
    ga, gb, gc, gd = (float(x) for x in gamma)
    if not (math.isclose(ga, gb) and math.isclose(gc, gd)):
        raise ValueError("symmetric family requires Gamma_A=Gamma_B and Gamma_C=Gamma_D")
    worst = 0.0
    for t in t_values:
        r1 = 2.0 * float(t)
        r2 = r1 / PHI
        velocity = rectangle_velocities(r1, r2, gamma, delta2)
        ub, vb = velocity[1]
        if abs(ub) < 1e-14:
            continue
        s = vb / ub
        fb, fa = zero_drift_direct(r1, r2, gamma, s, delta2)
        scale = max(1.0, abs(float(vb)))
        worst = max(worst, abs(fb) / scale, abs(fa) / scale)
    return float(worst)


def zero_drift_scan(
    gamma: Sequence[float], t: float, n_scan: int = 4000, delta2: float = RANKINE_DELTA2
) -> Dict[str, Any]:
    """Count roots of the direct drift equation on a logarithmic R2 grid.

    For each R2, s is chosen from the B condition, so F_B=0 by construction;
    roots are zeros of the remaining A condition.  This is a numerical scan,
    not a proof of absence of roots outside the scanned interval.
    """
    r1 = 2.0 * float(t)
    lo, hi = 0.10 * r1, 5.0 * r1

    def gfun(r2: float) -> float:
        velocity = rectangle_velocities(r1, r2, gamma, delta2)
        ua, va = velocity[0]
        ub, vb = velocity[1]
        if abs(ub) < 1e-14:
            return float("nan")
        return float(va + (vb / ub) * ua)

    grid = np.geomspace(lo, hi, int(n_scan))
    values = np.array([gfun(float(x)) for x in grid])
    roots: List[float] = []
    for i in range(len(grid) - 1):
        a, b = float(grid[i]), float(grid[i + 1])
        ya, yb = float(values[i]), float(values[i + 1])
        if not (math.isfinite(ya) and math.isfinite(yb)):
            continue
        if ya == 0.0:
            roots.append(a)
            continue
        if ya * yb > 0:
            continue
        left, right, yleft = a, b, ya
        for _ in range(70):
            middle = 0.5 * (left + right)
            ym = gfun(middle)
            if not math.isfinite(ym):
                break
            if yleft * ym <= 0:
                right = middle
            else:
                left, yleft = middle, ym
        roots.append(0.5 * (left + right))
    # Merge roots found in adjacent intervals or at grid points.
    roots.sort()
    merged: List[float] = []
    for root in roots:
        if not merged or abs(root - merged[-1]) > 1e-8 * max(1.0, abs(root)):
            merged.append(root)
    return {"t": float(t), "r1": r1, "interval": [lo, hi], "roots": merged, "root_count": len(merged)}


def fibonacci_spectrum() -> Dict[str, Any]:
    """Compute mu=(Gamma3+Gamma4)/(Gamma1+Gamma2) for table 2."""
    rows: List[Dict[str, Any]] = []
    for gamma, eps_claim, subset in PHI_TABLE2:
        mu = (gamma[2] + gamma[3]) / (gamma[0] + gamma[1])
        rows.append({
            "G": list(gamma), "mu": float(mu), "dev": float(abs(mu - PHI)),
            "mu_dev": float(abs(mu - PHI)),
            "eps_claim": float(eps_claim), "printed_epsilon_geometry": float(eps_claim),
            "subset": subset,
            "family": "aabb" if gamma[0] == gamma[1] else "abc",
            "cassini": list(cassini_coefficients(gamma)),
        })
    violations = 0
    for family in ("abc", "aabb"):
        subset = sorted((r for r in rows if r["family"] == family), key=lambda r: r["G"][0])
        deviations = [r["dev"] for r in subset]
        violations += sum(
            1 for i in range(len(deviations) - 1)
            if deviations[i + 1] > deviations[i] + 1e-15
        )
    return {"rows": rows, "binet_violations": violations,
            "max_dev": max(r["dev"] for r in rows),
            "note": "mu_dev is |(Gamma3+Gamma4)/(Gamma1+Gamma2)-phi|; printed epsilon is the separate geometric |R1/R2-phi| claim, not the same quantity."}


def rg_map(n_starts: int = 12, n_steps: int = 60) -> Dict[str, Any]:
    """Iterated merger map mu_{n+1}=1+1/mu_n and its asymptotic multiplier."""
    starts = [0.4 * (k + 1) for k in range(int(n_starts))]
    trajectories: List[List[float]] = []
    for start in starts:
        sequence = [float(start)]
        for _ in range(int(n_steps)):
            sequence.append(1.0 + 1.0 / sequence[-1])
            if abs(sequence[-1] - PHI) < 1e-15:
                break
        trajectories.append(sequence)
    ratios: List[float] = []
    xs: List[float] = []
    ys: List[float] = []
    for sequence in trajectories:
        for i in range(len(sequence) - 1):
            d0, d1 = abs(sequence[i] - PHI), abs(sequence[i + 1] - PHI)
            if 1e-14 < d0 < 1e-3 and d1 > 0:
                ratios.append(d1 / d0)
        for i, mu in enumerate(sequence):
            distance = abs(mu - PHI)
            if 1e-13 < distance < 0.1:
                xs.append(float(i)); ys.append(math.log(distance))
    ratio = float(np.median(ratios)) if ratios else None
    slope = None
    if len(xs) >= 2:
        design = np.vstack([xs, np.ones_like(xs)]).T
        slope = float(np.linalg.lstsq(design, np.asarray(ys), rcond=None)[0][0])
    multiplier = 1.0 / PHI**2
    return {
        "starts": starts, "trajectories": trajectories, "ratio": ratio,
        "multiplier_theory": multiplier,
        "rate_rel_dev": abs(ratio - multiplier) / multiplier if ratio is not None else None,
        "slope": slope, "slope_theory": math.log(multiplier),
        "all_converged": all(abs(seq[-1] - PHI) < 1e-12 for seq in trajectories),
    }


def d5_coefficients(g1: float, g2: float, r2: float) -> Dict[str, float]:
    """Coefficients S1,S2,S3 of the cubic in appendix G."""
    u = (g1 + g2) / (2.0 * math.pi * r2**2)
    w = g1 * g2 / (4.0 * math.pi**2 * r2**4)
    sqrt5 = math.sqrt(5.0)
    s1 = (17.0 - 33.0 / 5.0 * sqrt5) * u**2 + (-44.0 + 92.0 / 5.0 * sqrt5) * w
    s2 = (
        (627.0 / 10.0 - 273.0 / 10.0 * sqrt5) * u**4
        + (-2108.0 / 5.0 + 932.0 / 5.0 * sqrt5) * u**2 * w
        + (4536.0 / 5.0 - 2024.0 / 5.0 * sqrt5) * w**2
    )
    s3 = (
        (324.0 / 5.0 - 144.0 / 5.0 * sqrt5) * u**6
        + (-3552.0 / 5.0 + 1584.0 / 5.0 * sqrt5) * u**4 * w
        + (9744.0 / 5.0 - 4352.0 / 5.0 * sqrt5) * u**2 * w**2
    )
    return {"u": u, "w": w, "S1": s1, "S2": s2, "S3": s3}


def d5_modes(g1: float, g2: float, r2: float) -> Dict[str, Any]:
    """Roots of mu^3-S1*mu^2+S2*mu-S3 and growth rates sigma=sqrt(mu)."""
    coefficients = d5_coefficients(g1, g2, r2)
    roots = np.roots([1.0, -coefficients["S1"], coefficients["S2"], -coefficients["S3"]])
    real_roots: List[float] = []
    for root in roots:
        if abs(float(root.imag)) <= 1e-7 * max(1.0, abs(float(root.real))):
            real_roots.append(float(root.real))
    real_roots.sort(reverse=True)
    if len(real_roots) != 3 or any(mu < -1e-8 for mu in real_roots):
        raise ValueError(f"expected three nonnegative real roots, got {roots}")
    mu = [max(0.0, x) for x in real_roots]
    sigma = [math.sqrt(x) for x in mu]
    residuals = [abs(mu_i**3 - coefficients["S1"] * mu_i**2 + coefficients["S2"] * mu_i - coefficients["S3"]) for mu_i in mu]
    return {"coefficients": coefficients, "mu": mu, "sigma": sigma,
            "roots_raw": [[float(x.real), float(x.imag)] for x in roots],
            "max_polynomial_residual": max(residuals)}


def universal_spectrum() -> Dict[str, Any]:
    """Universal phi cubic and kappa constants from the monograph."""
    sqrt5 = math.sqrt(5.0)
    s1 = 34.0 - 52.0 / 5.0 * sqrt5
    s2 = (2001.0 - 828.0 * sqrt5) / 5.0
    s3 = (644.0 - 240.0 * sqrt5) / 5.0
    roots = np.roots([1.0, -s1, s2, -s3])
    real = sorted((float(x.real) for x in roots if abs(float(x.imag)) < 1e-8), reverse=True)
    if len(real) != 3:
        raise ValueError(f"universal cubic did not have three real roots: {roots}")
    mu = [max(0.0, x) for x in real]
    kappa = [math.sqrt(x) for x in mu]
    return {"S1": s1, "S2": s2, "S3": s3, "mu": mu, "kappa": kappa,
            "roots_raw": [[float(x.real), float(x.imag)] for x in roots]}


def lifetime_chain(
    g1: float = 1.0, g2: float = PHI, r2: float = 1.0,
    cs: float = 0.081, delta: float = 1.0,
) -> Dict[str, Any]:
    """D.7'/D.8' lifetime chain and the explicitly labelled calibration."""
    sigma = d5_modes(g1, g2, r2)["sigma"]
    gamma_sgs = cs**2 * delta**2 * (g1 + g2) / (2.0 * math.pi * r2**4)
    tau_phi = 1.0 / gamma_sgs
    # This calibration is deliberately not presented as an independent prediction:
    # it reproduces the upstream convention lambda(C_s0)=-0.009.
    gamma_cal = (sigma[0] + 0.009) / cs**2
    lambda_cs0 = sigma[0] - gamma_cal * cs**2
    cs_crit = math.sqrt(sigma[0] / gamma_cal)
    return {
        "sigma": sigma, "gamma_sgs": gamma_sgs, "tau_phi": tau_phi,
        "gamma_calibration": gamma_cal, "lambda_cs0": lambda_cs0,
        "cs_crit": cs_crit,
        "calibration_note": "gamma_calibration is fitted to lambda_cs0=-0.009; it is not an independent derivation.",
    }


def kirchoff_rhs(
    state: np.ndarray, gamma: Sequence[float], delta2: float = RANKINE_DELTA2,
    literal_monograph: bool = False,
) -> np.ndarray:
    """Alias with the conventional spelling used in research notebooks."""
    return induced_velocities(state, gamma, delta2, literal_monograph)


def rk4_step(
    state: np.ndarray, gamma: Sequence[float], dt: float,
    delta2: float = RANKINE_DELTA2, literal_monograph: bool = False,
) -> np.ndarray:
    k1 = kirchoff_rhs(state, gamma, delta2, literal_monograph)
    k2 = kirchoff_rhs(state + 0.5 * dt * k1, gamma, delta2, literal_monograph)
    k3 = kirchoff_rhs(state + 0.5 * dt * k2, gamma, delta2, literal_monograph)
    k4 = kirchoff_rhs(state + dt * k3, gamma, delta2, literal_monograph)
    return state + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def trajectory_diagnostics(state: np.ndarray, gamma: Sequence[float]) -> Dict[str, float]:
    r1 = float(np.linalg.norm(state[1] - state[0]))
    lower_center = 0.5 * (state[0] + state[1])
    upper_center = 0.5 * (state[2] + state[3])
    r2 = float(np.linalg.norm(upper_center - lower_center))
    g = np.asarray(gamma, dtype=float)
    impulse = np.sum(g[:, None] * state, axis=0)
    return {"R1": r1, "R2": r2, "rho": r1 / r2 if r2 else 0.0,
            "impulse_x": float(impulse[0]), "impulse_y": float(impulse[1])}


def integrate_trajectory(
    gamma: Sequence[float], r2: float = 1.0, dt: float = 0.001,
    steps: int = 1000, record_every: int = 2, perturbation: float = 1e-4,
    rho: float = PHI, literal_monograph: bool = False,
) -> Dict[str, Any]:
    """RK4 trajectory of a perturbed two-layer rectangular configuration."""
    r1 = rho * r2
    base = rectangular_positions(r1, r2)
    pattern = np.array([[1.0, -0.6], [-0.7, 0.5], [0.4, -0.3], [-0.2, 0.1]])
    state = base + float(perturbation) * pattern
    rows: List[Dict[str, float]] = []
    for step in range(int(steps) + 1):
        if step % int(record_every) == 0 or step == int(steps):
            row = {"step": step, "time": step * dt}
            row.update(trajectory_diagnostics(state, gamma))
            rows.append(row)
        if step < int(steps):
            state = rk4_step(state, gamma, dt, literal_monograph=literal_monograph)
    return {"gamma": list(gamma), "r2_initial": r2, "rho_initial": rho,
            "dt": dt, "steps": steps, "record_every": record_every,
            "perturbation": perturbation, "literal_monograph": literal_monograph,
            "rows": rows, "final_state": state.tolist()}


def kirchhoff_jacobian(
    positions: Sequence[Sequence[float]],
    circulations: Sequence[float],
    delta2: float = RANKINE_DELTA2,
    literal_monograph: bool = False,
) -> np.ndarray:
    """Analytic Jacobian of the standard (or literal-extract) Kirchhoff RHS.

    The state ordering is (x0,y0,x1,y1,...).  Away from the Rankine cutoff,
    derivatives use q=r^2; inside the cutoff q is replaced by a constant
    delta2.  This is an independent implementation, not a call to upstream code.
    """
    p = np.asarray(positions, dtype=float)
    g = np.asarray(circulations, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) != len(g):
        raise ValueError("positions and circulations must have matching Nx2/N shapes")
    if np.any(g == 0) and literal_monograph:
        raise ValueError("zero circulation is not defined in the literal convention")
    n = len(p)
    jacobian = np.zeros((2 * n, 2 * n), dtype=float)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            dx, dy = p[i] - p[j]
            q = float(dx * dx + dy * dy)
            coefficient = g[j] / (2.0 * math.pi)
            if q > float(delta2):
                q2 = q * q
                # Derivatives of (-dy/q, dx/q) with respect to (dx,dy).
                block = coefficient * np.array([
                    [2.0 * dx * dy / q2, (dy * dy - dx * dx) / q2],
                    [(dy * dy - dx * dx) / q2, -2.0 * dx * dy / q2],
                ])
            else:
                # Inside the Rankine core the denominator is constant.
                block = coefficient * np.array([
                    [0.0, -1.0 / float(delta2)],
                    [1.0 / float(delta2), 0.0],
                ])
            if literal_monograph:
                block = block / g[i]
            jacobian[2*i:2*i+2, 2*i:2*i+2] += block
            jacobian[2*i:2*i+2, 2*j:2*j+2] -= block
    return jacobian


def direct_linearization(
    gamma: Sequence[float], r2: float = 1.0, rho: float = PHI,
    delta2: float = RANKINE_DELTA2, literal_monograph: bool = False,
    fd_step: float = 1e-6,
) -> Dict[str, Any]:
    """Linearize the four-vortex rectangle and compare analytic/FD Jacobians.

    The monograph's D.5 spectrum refers to the symmetric rectangle with
    R1/R2=rho (normally rho=phi), circulations (g1,g1,g2,g2), and the standard
    Kirchhoff velocity convention.  The returned rates are not DNS validation.
    """
    if len(gamma) != 4:
        raise ValueError("direct_linearization expects four circulations")
    positions = rectangular_positions(rho * r2, r2)
    analytic = kirchhoff_jacobian(positions, gamma, delta2, literal_monograph)
    eigenvalues = np.linalg.eigvals(analytic)
    scale = max(1.0, float(np.max(np.abs(eigenvalues))))
    tolerance = 2e-7 * scale
    positive = sorted(
        (float(x.real) for x in eigenvalues
         if abs(float(x.imag)) <= tolerance and float(x.real) > tolerance),
        reverse=True,
    )
    zero_count = int(sum(abs(complex(x)) <= tolerance for x in eigenvalues))

    # Central finite differences provide an independent Jacobian check.
    def rhs(flat: np.ndarray) -> np.ndarray:
        return induced_velocities(
            flat.reshape(4, 2), gamma, delta2, literal_monograph
        ).reshape(-1)

    fd = np.zeros((8, 8), dtype=float)
    flat = positions.reshape(-1)
    for k in range(8):
        offset = np.zeros(8)
        offset[k] = fd_step
        fd[:, k] = (rhs(flat + offset) - rhs(flat - offset)) / (2.0 * fd_step)
    error = float(np.max(np.abs(analytic - fd)))
    denominator = max(1.0, float(np.max(np.abs(analytic))))
    return {
        "positions": positions.tolist(), "gamma": list(gamma), "r2": r2, "rho": rho,
        "literal_monograph": literal_monograph,
        "eigenvalues": [[float(x.real), float(x.imag)] for x in eigenvalues],
        "positive_rates": positive, "zero_mode_count": zero_count,
        "jacobian_fd_max_abs_error": error,
        "jacobian_fd_scaled_error": error / denominator,
        "fd_step": fd_step,
    }


def kinetic_energy_proxy(positions: Sequence[Sequence[float]], circulations: Sequence[float]) -> float:
    """The monograph's E_kin diagnostic (not the full fluid kinetic energy).

    E = sum_k Gamma_k^2/(4*pi) * sum_{j != k} 1/r_kj^2.
    Unlike the Hamiltonian, this expression uses unregularized pair distances.
    """
    p = np.asarray(positions, dtype=float)
    g = np.asarray(circulations, dtype=float)
    total = 0.0
    for i in range(len(p)):
        for j in range(len(p)):
            if i == j:
                continue
            q = float(np.sum((p[i] - p[j]) ** 2))
            if q <= 0:
                raise ValueError("coincident vortices make the unregularized energy proxy infinite")
            total += float(g[i] ** 2 / (4.0 * math.pi * q))
    return float(total)


def hamiltonian(
    positions: Sequence[Sequence[float]], circulations: Sequence[float],
    delta2: Optional[float] = None,
) -> float:
    """H=-sum_{i<j} Gamma_i Gamma_j log(r_ij)/(4*pi).

    If delta2 is supplied, log(sqrt(max(r^2,delta2))) is used as a regularized
    diagnostic; the default uses the unregularized distances in equation (1).
    """
    p = np.asarray(positions, dtype=float)
    g = np.asarray(circulations, dtype=float)
    value = 0.0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            q = float(np.sum((p[i] - p[j]) ** 2))
            if delta2 is not None:
                q = max(q, float(delta2))
            if q <= 0:
                raise ValueError("coincident vortices make the Hamiltonian infinite")
            value -= float(g[i] * g[j] / (4.0 * math.pi) * math.log(math.sqrt(q)))
    return float(value)


def turnover_time(g1: float, g2: float, r2: float = 1.0) -> float:
    """Delta t_turnover = 2*pi*R2^2/(Gamma_1+Gamma_2), as defined in DOCX §5.5."""
    if g1 + g2 == 0:
        raise ValueError("turnover time is undefined for zero total circulation")
    return float(2.0 * math.pi * r2**2 / (g1 + g2))


def lifetime_in_turnovers(
    g1: float = 1.0, g2: float = PHI, r2: float = 1.0,
    cs: float = 0.081, delta: float = 1.0,
) -> Dict[str, float]:
    """Convert tau_phi to model-time units and to the stated turnover units."""
    chain = lifetime_chain(g1, g2, r2, cs, delta)
    turnover = turnover_time(g1, g2, r2)
    return {
        "tau_phi_model_time": chain["tau_phi"],
        "turnover_model_time": turnover,
        "tau_phi_in_turnovers": chain["tau_phi"] / turnover,
        "closed_form_tau_over_turnover": r2**2 / (cs**2 * delta**2),
        "gamma_sgs": chain["gamma_sgs"],
    }


def dominant_frequency(series: Sequence[float], dt: float) -> Dict[str, Any]:
    """Hann-windowed rFFT dominant positive frequency with an explicit bin index."""
    x = np.asarray(series, dtype=float)
    if x.ndim != 1 or len(x) < 2 or dt <= 0:
        raise ValueError("series must be one-dimensional and dt must be positive")
    centered = x - float(np.mean(x))
    if float(np.std(centered)) < 1e-16:
        return {"frequency": None, "bin_index": None, "amplitude": 0.0,
                "n": len(x), "dt": dt, "reason": "constant series"}
    spectrum = np.abs(np.fft.rfft(centered * np.hanning(len(x))))
    frequencies = np.fft.rfftfreq(len(x), d=dt)
    positive = np.flatnonzero(frequencies > 0)
    if not len(positive):
        return {"frequency": None, "bin_index": None, "amplitude": 0.0,
                "n": len(x), "dt": dt, "reason": "no positive FFT bin"}
    local = int(np.argmax(spectrum[positive]))
    index = int(positive[local])
    return {"frequency": float(frequencies[index]), "bin_index": index,
            "amplitude": float(spectrum[index]), "n": len(x), "dt": dt,
            "frequency_resolution": float(1.0 / (len(x) * dt))}
