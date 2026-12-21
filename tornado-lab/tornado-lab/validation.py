#!/usr/bin/env python3
"""Analytical validation suite for the spectral research laboratory.

Three deliberately separate checks are provided:

* ``taylor_green``: the exact planar Taylor--Green solution embedded in the
  periodic 3-D spectral solver.  It is not a claim of a closed-form general
  3-D Taylor--Green solution.
* ``abc``: a genuine 3-D ABC/Beltrami exact solution with viscous decay.
* ``lamb_oseen``: an axisymmetric viscous vortex-core check.  The vorticity
  obeys the radial heat equation; a Crank--Nicolson radial solver is compared
  with the Lamb--Oseen Gaussian and azimuthal velocity profile.

No gyre operator, Coriolis force, or phi seed is used in these validations.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

from solver import DEFAULT_CONFIG, TornadoSimulation


def _trapz(values: np.ndarray, coordinates: np.ndarray) -> float:
    function = getattr(np, "trapezoid", None)
    if function is None:  # NumPy < 2.0 compatibility
        function = np.trapz
    return float(function(values, coordinates))


def lamb_oseen_profile(
    radius: np.ndarray | float,
    gamma: float = 1.0,
    viscosity: float = 0.1,
    time: float = 0.2,
) -> Dict[str, np.ndarray]:
    """Lamb--Oseen azimuthal velocity and axial vorticity at ``time > 0``.

    u_theta = Gamma/(2*pi*r) * (1-exp(-r^2/(4*nu*t)))
    omega_z = Gamma/(4*pi*nu*t) * exp(-r^2/(4*nu*t)).
    The t=0 delta vortex is singular, so numerical initializations must start
    at a positive t0 with the corresponding Gaussian profile.
    """
    if viscosity <= 0 or time <= 0:
        raise ValueError("viscosity and time must be positive")
    r = np.asarray(radius, dtype=float)
    if np.any(r < 0):
        raise ValueError("radius must be nonnegative")
    safe_r = np.where(r > 0, r, 1.0)
    exponent = np.exp(-r**2 / (4.0 * viscosity * time))
    omega = gamma / (4.0 * math.pi * viscosity * time) * exponent
    velocity = gamma / (2.0 * math.pi * safe_r) * (1.0 - exponent)
    velocity = np.where(r > 0, velocity, 0.0)
    return {"radius": r, "u_theta": velocity, "omega_z": omega}


def _thomas(
    lower: np.ndarray, diagonal: np.ndarray, upper: np.ndarray, rhs: np.ndarray
) -> np.ndarray:
    """Solve a tridiagonal system without a dense matrix or SciPy."""
    n = len(diagonal)
    if n == 1:
        return rhs / diagonal
    c = upper.copy()
    d = diagonal.copy()
    b = rhs.copy()
    for i in range(1, n):
        factor = lower[i - 1] / d[i - 1]
        d[i] -= factor * c[i - 1]
        b[i] -= factor * b[i - 1]
    result = np.zeros(n, dtype=float)
    result[-1] = b[-1] / d[-1]
    for i in range(n - 2, -1, -1):
        result[i] = (b[i] - c[i] * result[i + 1]) / d[i]
    return result


def _radial_laplacian_coefficients(n: int, dr: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tridiagonal radial Laplacian with symmetry at r=0 and omega(R)=0."""
    lower = np.zeros(n - 1, dtype=float)
    diagonal = np.zeros(n, dtype=float)
    upper = np.zeros(n - 1, dtype=float)
    # At the origin, laplacian(omega) = 4*(omega_1-omega_0)/dr^2.
    diagonal[0] = -4.0 / dr**2
    upper[0] = 4.0 / dr**2
    for i in range(1, n - 1):
        r = i * dr
        lower[i - 1] = 1.0 / dr**2 - 1.0 / (2.0 * r * dr)
        diagonal[i] = -2.0 / dr**2
        upper[i] = 1.0 / dr**2 + 1.0 / (2.0 * r * dr)
    # The last row is replaced by the Dirichlet condition in the CN system.
    diagonal[-1] = 0.0
    lower[-1] = 0.0
    return lower, diagonal, upper


def _tridiagonal_matvec(
    lower: np.ndarray, diagonal: np.ndarray, upper: np.ndarray, vector: np.ndarray
) -> np.ndarray:
    result = diagonal * vector
    result[:-1] += upper * vector[1:]
    result[1:] += lower * vector[:-1]
    return result


def radial_lamb_oseen_validation(
    n: int = 512,
    radius_max: float = 8.0,
    gamma: float = 1.0,
    viscosity: float = 0.1,
    t0: float = 0.1,
    t1: float = 0.3,
    dt: float = 0.0005,
    return_series: bool = False,
) -> Dict[str, Any]:
    """Validate radial viscous diffusion against the Lamb--Oseen solution.

    The initial Gaussian at t0 is evolved with Crank--Nicolson.  The outer
    Dirichlet boundary is placed far enough away that its influence is small
    for the default parameters; this limitation is reported explicitly.
    """
    if n < 16 or radius_max <= 0 or not (0 < t0 < t1) or dt <= 0:
        raise ValueError("invalid radial validation parameters")
    dr = radius_max / n
    radius = np.linspace(0.0, radius_max, n + 1)
    initial = lamb_oseen_profile(radius, gamma, viscosity, t0)
    omega = initial["omega_z"].copy()
    omega[-1] = 0.0
    lower, diagonal, upper = _radial_laplacian_coefficients(n + 1, dr)
    steps = max(1, int(math.ceil((t1 - t0) / dt)))
    actual_dt = (t1 - t0) / steps
    alpha = 0.5 * actual_dt * viscosity

    # A = I-alpha*L, B = I+alpha*L.  Replace the outer row by omega_N=0.
    a_lower = -alpha * lower
    a_diagonal = 1.0 - alpha * diagonal
    a_upper = -alpha * upper
    b_lower = alpha * lower
    b_diagonal = 1.0 + alpha * diagonal
    b_upper = alpha * upper
    a_lower[-1] = 0.0
    a_diagonal[-1] = 1.0
    b_lower[-1] = 0.0
    b_diagonal[-1] = 0.0
    b_upper[-1] = 0.0

    for _ in range(steps):
        rhs = _tridiagonal_matvec(b_lower, b_diagonal, b_upper, omega)
        rhs[-1] = 0.0
        omega = _thomas(a_lower, a_diagonal, a_upper, rhs)
        omega[-1] = 0.0

    exact = lamb_oseen_profile(radius, gamma, viscosity, t1)
    exact_omega = exact["omega_z"]
    exact_velocity = exact["u_theta"]
    omega_error = omega - exact_omega
    omega_denominator = max(_trapz(exact_omega**2 * radius, radius), 1e-30)
    omega_relative = math.sqrt(max(_trapz(omega_error**2 * radius, radius), 0.0) / omega_denominator)

    # Recover u_theta from the numerical vorticity by radial integration.
    integrand = omega * radius
    cumulative = np.zeros_like(radius)
    cumulative[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dr)
    numerical_velocity = np.zeros_like(radius)
    numerical_velocity[1:] = cumulative[1:] / radius[1:]
    velocity_error = numerical_velocity - exact_velocity
    velocity_denominator = max(_trapz(exact_velocity**2 * radius, radius), 1e-30)
    velocity_relative = math.sqrt(
        max(_trapz(velocity_error**2 * radius, radius), 0.0) / velocity_denominator
    )
    result: Dict[str, Any] = {
        "kind": "lamb_oseen",
        "method": "Crank-Nicolson radial heat equation; no advection or gyre operator",
        "n": n, "radius_max": radius_max, "dr": dr,
        "gamma": gamma, "viscosity": viscosity, "t0": t0, "t1": t1,
        "requested_dt": dt, "actual_dt": actual_dt, "steps": steps,
        "omega_l2_relative_error": omega_relative,
        "velocity_l2_relative_error": velocity_relative,
        "omega_max_abs_error": float(np.max(np.abs(omega_error))),
        "velocity_max_abs_error": float(np.max(np.abs(velocity_error))),
        "boundary_note": "Finite radial Dirichlet boundary; default Rmax=8 makes its influence negligible for these parameters.",
        "scope": "Axisymmetric viscous vortex-core validation, not a 3-D tornado validation.",
    }
    if return_series:
        result["series"] = {
            "radius": radius.tolist(),
            "omega_numerical": omega.tolist(),
            "omega_exact": exact_omega.tolist(),
            "u_theta_numerical": numerical_velocity.tolist(),
            "u_theta_exact": exact_velocity.tolist(),
        }
    return result


def radial_convergence_validation(
    grids: Tuple[int, ...] = (64, 128, 256, 512),
    **parameters: Any,
) -> Dict[str, Any]:
    """Measure spatial convergence of the independent radial solver.

    The same physical initial/final times and time step are used for every
    grid.  Observed orders are diagnostic only; they are not a proof of
    convergence for a nonlinear or unresolved flow.
    """
    if len(grids) < 2 or any(n < 16 for n in grids):
        raise ValueError("at least two grids with n>=16 are required")
    rows = [radial_lamb_oseen_validation(n=n, **parameters) for n in grids]
    omega_errors = [row["omega_l2_relative_error"] for row in rows]
    velocity_errors = [row["velocity_l2_relative_error"] for row in rows]
    omega_orders = [
        math.log2(omega_errors[i - 1] / max(omega_errors[i], 1e-30))
        for i in range(1, len(rows))
    ]
    velocity_orders = [
        math.log2(velocity_errors[i - 1] / max(velocity_errors[i], 1e-30))
        for i in range(1, len(rows))
    ]
    return {
        "kind": "lamb_oseen_convergence",
        "grids": list(grids),
        "omega_l2_relative_errors": omega_errors,
        "velocity_l2_relative_errors": velocity_errors,
        "omega_observed_orders": omega_orders,
        "velocity_observed_orders": velocity_orders,
        "scope": "Radial viscous diffusion only; no advection, Coriolis force, or phi/gyre operator.",
        "runs": rows,
    }


def spectral_validation(
    kind: str,
    grid: int = 16,
    re: float = 20.0,
    dt: float = 0.02,
    steps: int = 25,
) -> Dict[str, Any]:
    """Run one analytical spectral validation and return scalar diagnostics."""
    if kind not in ("taylor_green", "abc"):
        raise ValueError("kind must be taylor_green or abc")
    config = dict(DEFAULT_CONFIG)
    config.update({
        "grid": grid, "re": re, "dt": dt,
        "mode": "control", "rotation": False,
        "initial_condition": kind, "normalize_energy": False,
        "gain": 0.0, "tornado_seed": 0.0,
    })
    simulation = TornadoSimulation(config)
    initial = dict(simulation.last_validation)
    remaining = int(steps)
    while remaining > 0:
        count = min(30, remaining)
        simulation.step(count)
        remaining -= count
    final = dict(simulation.last_validation)
    return {
        "kind": kind,
        "method": "3D pseudo-spectral incompressible Navier-Stokes, Heun RK2",
        "grid": grid, "re": re, "viscosity": 1.0 / re,
        "dt": dt, "steps": int(steps), "time": simulation.time,
        "initial": initial, "final": final,
        "divergence_max": simulation.history[-1]["divergence_max"],
        "validation_history": simulation.validation_history,
        "history": simulation.history,
        "scope": simulation.geometry.get("description", kind),
    }


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _write_history_csv(path: Path, rows: list[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run_suite(
    output: Path,
    grid: int = 16,
    re: float = 20.0,
    dt: float = 0.02,
    steps: int = 25,
    lamb_grid: int = 512,
    convergence: bool = True,
) -> Dict[str, Any]:
    """Run all validations and write JSON plus time-series CSV artifacts."""
    output.mkdir(parents=True, exist_ok=True)
    results: Dict[str, Any] = {}
    for kind in ("taylor_green", "abc"):
        result = spectral_validation(kind, grid=grid, re=re, dt=dt, steps=steps)
        results[kind] = result
        _write_history_csv(output / f"{kind}_history.csv", result["history"])
        _write_history_csv(output / f"{kind}_validation.csv", result["validation_history"])
        # Keep the main JSON compact; full time series are in the CSV files.
        results[kind] = {key: value for key, value in result.items()
                         if key not in ("history", "validation_history")}
    radial = radial_lamb_oseen_validation(n=lamb_grid, return_series=True)
    series = radial.pop("series")
    if convergence:
        radial["convergence"] = radial_convergence_validation()
        _write_json(output / "lamb_oseen_convergence.json", radial["convergence"])
    results["lamb_oseen"] = radial
    _write_json(output / "validation_results.json", results)
    _write_history_csv(output / "lamb_oseen_profile.csv", [
        {
            "radius": r,
            "omega_numerical": omega_num,
            "omega_exact": omega_exact,
            "u_theta_numerical": velocity_num,
            "u_theta_exact": velocity_exact,
        }
        for r, omega_num, omega_exact, velocity_num, velocity_exact in zip(
            series["radius"], series["omega_numerical"], series["omega_exact"],
            series["u_theta_numerical"], series["u_theta_exact"]
        )
    ])
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/validation"))
    parser.add_argument("--grid", type=int, default=16, choices=(8, 16, 24, 32))
    parser.add_argument("--re", type=float, default=20.0)
    parser.add_argument("--dt", type=float, default=0.02)
    parser.add_argument("--steps", type=int, default=25)
    parser.add_argument("--lamb-grid", type=int, default=512)
    parser.add_argument("--no-convergence", action="store_true",
                        help="skip the additional radial grid-refinement runs")
    args = parser.parse_args()
    results = run_suite(args.output, grid=args.grid, re=args.re, dt=args.dt,
                        steps=args.steps, lamb_grid=args.lamb_grid,
                        convergence=not args.no_convergence)
    summary = {
        kind: {
            "final": value["final"] if kind != "lamb_oseen" else {
                "omega_l2_relative_error": value["omega_l2_relative_error"],
                "velocity_l2_relative_error": value["velocity_l2_relative_error"],
            },
            "divergence_max": value.get("divergence_max"),
        }
        for kind, value in results.items()
    }
    _write_json(args.output / "summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
