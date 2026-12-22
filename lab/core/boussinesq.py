"""Dimensionless Boussinesq extension of the archive's Phi-Gyre solver.

This module reuses SpectralGrid and initial_phi_field. It solves a periodic,
incompressible Boussinesq system with a buoyancy perturbation b and constant
background stratification N2. It is NOT a variable-density/compressible model,
not an atmospheric-unit model, and not empirically calibrated.

Equations (dimensionless):
    du/dt = P[u x omega + b e_z] + Re^-1 Laplacian(u)
    db/dt = -u.grad(b) - N2*w + (Re*Pr)^-1 Laplacian(b)
    div(u) = 0

Here b is buoyancy acceleration in the chosen nondimensionalization, N2 is the
squared background buoyancy frequency in corresponding nondimensional units,
and Pr is the Prandtl number. Periodic boundaries are inherited from the
archive's spectral grid.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np

from core.solver import DEFAULT_CONFIG, SpectralGrid, _cross, initial_phi_field


DEFAULT_BUOYANCY_CONFIG: Dict[str, Any] = {
    "grid": 16,
    "re": 400.0,
    "prandtl": 0.71,
    "n2": 0.25,
    "dt": 0.005,
    "steps": 100,
    "radial_inflow": 0.04,
    "updraft": 0.12,
    "seed": 424242,
    "circulation_scale": 0.035,
    "tornado_seed": 1.0,
    "les_enabled": False,
    "smagorinsky_cs": 0.16,
    "turbulent_prandtl": 0.7,
}


def _jsonable(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def _finite(value: float) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise FloatingPointError("non-finite diagnostic encountered")
    return value


class BoussinesqTornadoSimulation:
    """Coupled velocity/buoyancy solver on the archive's periodic FFT grid."""

    def __init__(self, config: Optional[Dict[str, Any]] = None):
        self.config = dict(DEFAULT_BUOYANCY_CONFIG)
        if config:
            unknown = set(config) - set(self.config)
            if unknown:
                raise ValueError(f"unknown configuration keys: {sorted(unknown)}")
            self.config.update(config)
        self.config["grid"] = int(self.config["grid"])
        self.config["re"] = float(self.config["re"])
        self.config["prandtl"] = float(self.config["prandtl"])
        self.config["n2"] = float(self.config["n2"])
        self.config["dt"] = float(self.config["dt"])
        self.config["steps"] = int(self.config["steps"])
        self.config["les_enabled"] = bool(self.config["les_enabled"])
        self.config["smagorinsky_cs"] = float(self.config["smagorinsky_cs"])
        self.config["turbulent_prandtl"] = float(self.config["turbulent_prandtl"])
        if self.config["re"] <= 0 or self.config["prandtl"] <= 0 or self.config["dt"] <= 0:
            raise ValueError("re, prandtl and dt must be positive")
        if self.config["smagorinsky_cs"] < 0 or self.config["turbulent_prandtl"] <= 0:
            raise ValueError("smagorinsky_cs must be non-negative and turbulent_prandtl positive")
        if self.config["steps"] < 0:
            raise ValueError("steps must be non-negative")
        self.grid = SpectralGrid(self.config["grid"])
        self.u_hat, self.geometry = initial_phi_field(
            self.grid,
            circulation_scale=float(self.config["circulation_scale"]),
            tornado_seed=float(self.config["tornado_seed"]),
            seed=int(self.config["seed"]),
        )
        self.u_hat = self._add_inflow_updraft(self.u_hat)
        self.b_hat = self._initial_buoyancy()
        self.time = 0.0
        self.history = [self.diagnostics()]

    def _add_inflow_updraft(self, u_hat: np.ndarray) -> np.ndarray:
        """Add explicitly parameterized radial inflow and vertical updraft.

        This is a synthetic initial-condition perturbation in dimensionless
        coordinates. The Leray projection restores the archive's div-free
        constraint; the parameters are not fitted to an observed tornado.
        """
        X, Y, Z = self.grid.X, self.grid.Y, self.grid.Z
        dx = (X - math.pi + math.pi) % (2 * math.pi) - math.pi
        dy = (Y - math.pi + math.pi) % (2 * math.pi) - math.pi
        dz = (Z - math.pi + math.pi) % (2 * math.pi) - math.pi
        r = np.sqrt(dx * dx + dy * dy)
        envelope = np.exp(-r * r / (2 * 0.85**2)) * np.exp(-dz * dz / (2 * 1.7**2))
        radial = -float(self.config["radial_inflow"]) * (r / 0.85) * envelope
        safe_r = np.where(r > 1e-12, r, 1.0)
        u = self.grid.velocity(u_hat).copy()
        u[0] += radial * dx / safe_r
        u[1] += radial * dy / safe_r
        u[2] += float(self.config["updraft"]) * np.exp(-r * r / (2 * 0.42**2)) * np.exp(-dz * dz / (2 * 1.8**2))
        return self.grid.project(self.grid.fft(u))

    def _initial_buoyancy(self) -> np.ndarray:
        # A smooth, localized buoyancy anomaly around the archive's central seed.
        # Its amplitude is a dimensionless model parameter, not a measured temperature.
        X, Y, Z = self.grid.X, self.grid.Y, self.grid.Z
        dx = (X - math.pi + math.pi) % (2 * math.pi) - math.pi
        dy = (Y - math.pi + math.pi) % (2 * math.pi) - math.pi
        dz = (Z - math.pi + math.pi) % (2 * math.pi) - math.pi
        r2 = dx * dx + dy * dy
        b0 = 0.08 * np.exp(-r2 / (2 * 0.55**2)) * np.exp(-dz**2 / (2 * 1.5**2))
        b0 -= np.mean(b0)
        return self.grid.fft(b0)

    def _velocity_gradient(self, u_hat: np.ndarray) -> np.ndarray:
        """Return grad_u[i,j] = d(u_i)/d(x_j) in physical space."""
        u = self.grid.velocity(u_hat)
        grad = np.empty((3, 3, self.grid.n, self.grid.n, self.grid.n), dtype=float)
        for i in range(3):
            uh = u_hat[i]
            grad[i, 0] = self.grid.ifft(1j * self.grid.kx * uh)
            grad[i, 1] = self.grid.ifft(1j * self.grid.ky * uh)
            grad[i, 2] = self.grid.ifft(1j * self.grid.kz * uh)
        return grad

    def _les_fields(self, u_hat: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Smagorinsky eddy viscosity, strain tensor and strain magnitude.

        The closure is explicitly optional. It is a constant-Cs, non-dynamic
        Smagorinsky model on the periodic spectral grid, not a calibrated
        atmospheric turbulence model.
        """
        grad = self._velocity_gradient(u_hat)
        strain = 0.5 * (grad + np.swapaxes(grad, 0, 1))
        strain_sq = np.sum(strain * strain, axis=(0, 1))
        strain_mag = np.sqrt(np.maximum(2.0 * strain_sq, 0.0))
        delta = self.grid.length / self.grid.n
        cs = self.config["smagorinsky_cs"]
        nu_t = (cs * delta) ** 2 * strain_mag if self.config["les_enabled"] else np.zeros_like(strain_mag)
        return nu_t, strain, strain_mag

    def _velocity_rhs(self, u_hat: np.ndarray, b_hat: np.ndarray) -> np.ndarray:
        u = self.grid.velocity(u_hat)
        omega = self.grid.vorticity(u_hat)
        b = self.grid.ifft(b_hat)
        force = _cross(u, omega)
        force[2] += b
        rhs = self.grid.fft(force) - (1.0 / self.config["re"]) * self.grid.k2[None, ...] * u_hat
        if self.config["les_enabled"]:
            nu_t, strain, _ = self._les_fields(u_hat)
            # Divergence of the modeled SGS stress 2*nu_t*S_ij.
            for i in range(3):
                stress_div_hat = np.zeros((self.grid.n,) * 3, dtype=np.complex128)
                for j, wave in enumerate((self.grid.kx, self.grid.ky, self.grid.kz)):
                    stress_hat = self.grid.fft(2.0 * nu_t * strain[i, j])
                    stress_div_hat += 1j * wave * stress_hat
                rhs[i] += stress_div_hat
        return self.grid.project(rhs)

    def _buoyancy_rhs(self, u_hat: np.ndarray, b_hat: np.ndarray) -> np.ndarray:
        u = self.grid.velocity(u_hat)
        b = self.grid.ifft(b_hat)
        grad_b = np.stack([
            self.grid.ifft(1j * self.grid.kx * b_hat),
            self.grid.ifft(1j * self.grid.ky * b_hat),
            self.grid.ifft(1j * self.grid.kz * b_hat),
        ])
        advective = np.sum(u * grad_b, axis=0)
        w = u[2]
        diffusivity = 1.0 / (self.config["re"] * self.config["prandtl"])
        rhs = self.grid.fft(-advective - self.config["n2"] * w)
        rhs -= diffusivity * self.grid.k2 * b_hat
        if self.config["les_enabled"]:
            nu_t, _, _ = self._les_fields(u_hat)
            kappa_t = nu_t / self.config["turbulent_prandtl"]
            grad_b = (
                self.grid.ifft(1j * self.grid.kx * b_hat),
                self.grid.ifft(1j * self.grid.ky * b_hat),
                self.grid.ifft(1j * self.grid.kz * b_hat),
            )
            for j, wave in enumerate((self.grid.kx, self.grid.ky, self.grid.kz)):
                flux_hat = self.grid.fft(kappa_t * grad_b[j])
                rhs += 1j * wave * flux_hat
        rhs *= self.grid.dealias
        rhs[0, 0, 0] = 0.0
        return rhs

    def step_once(self) -> Dict[str, float]:
        dt = self.config["dt"]
        ku1 = self._velocity_rhs(self.u_hat, self.b_hat)
        kb1 = self._buoyancy_rhs(self.u_hat, self.b_hat)
        u_pred = self.grid.project(self.u_hat + dt * ku1)
        b_pred = self.grid.fft(self.grid.ifft(self.b_hat + dt * kb1))
        b_pred *= self.grid.dealias
        ku2 = self._velocity_rhs(u_pred, b_pred)
        kb2 = self._buoyancy_rhs(u_pred, b_pred)
        self.u_hat = self.grid.project(self.u_hat + 0.5 * dt * (ku1 + ku2))
        self.b_hat = self.grid.fft(self.grid.ifft(self.b_hat + 0.5 * dt * (kb1 + kb2)))
        self.b_hat *= self.grid.dealias
        self.b_hat[0, 0, 0] = 0.0
        self.time += dt
        record = self.diagnostics()
        self.history.append(record)
        return record

    def step(self, steps: Optional[int] = None) -> Dict[str, float]:
        count = self.config["steps"] if steps is None else int(steps)
        if count < 0:
            raise ValueError("steps must be non-negative")
        for _ in range(count):
            self.step_once()
        return self.history[-1]

    def pressure(self) -> np.ndarray:
        """Recover zero-mean pressure from the instantaneous Poisson equation.

        Laplacian(p) = -div((u.grad)u) + d(b)/dz.
        The spatial mean is set to zero, as pressure is defined up to a constant.
        """
        u = self.grid.velocity(self.u_hat)
        b_hat = self.b_hat
        # Compute grad(u_j) spectrally and div(u.grad u) in physical space.
        grad_u = np.empty((3, 3, self.grid.n, self.grid.n, self.grid.n))
        for j in range(3):
            uh = self.grid.fft(u[j])
            grad_u[j, 0] = self.grid.ifft(1j * self.grid.kx * uh)
            grad_u[j, 1] = self.grid.ifft(1j * self.grid.ky * uh)
            grad_u[j, 2] = self.grid.ifft(1j * self.grid.kz * uh)
        adv = np.einsum("i...,ji...->j...", u, grad_u)
        adv_hat = self.grid.fft(adv)
        div_adv_hat = 1j * (self.grid.kx * adv_hat[0] + self.grid.ky * adv_hat[1] + self.grid.kz * adv_hat[2])
        dbdz_hat = 1j * self.grid.kz * b_hat
        rhs_hat = -div_adv_hat + dbdz_hat
        p_hat = np.zeros_like(rhs_hat)
        nonzero = self.grid.k2 > 0
        p_hat[nonzero] = -rhs_hat[nonzero] / self.grid.k2[nonzero]
        p = self.grid.ifft(p_hat)
        return p - np.mean(p)

    def diagnostics(self) -> Dict[str, float]:
        u = self.grid.velocity(self.u_hat)
        omega = self.grid.vorticity(self.u_hat)
        b = self.grid.ifft(self.b_hat)
        wmag = np.sqrt(np.sum(omega**2, axis=0))
        div = self.grid.divergence(self.u_hat)
        # omega_i * (d u_i / d x_j) * omega_j: local vortex-stretching term.
        grad_u = np.empty((3, 3, self.grid.n, self.grid.n, self.grid.n))
        for i in range(3):
            uh = self.grid.fft(u[i])
            grad_u[i, 0] = self.grid.ifft(1j * self.grid.kx * uh)
            grad_u[i, 1] = self.grid.ifft(1j * self.grid.ky * uh)
            grad_u[i, 2] = self.grid.ifft(1j * self.grid.kz * uh)
        stretching = np.einsum("i...,ij...,j...->...", omega, grad_u, omega)
        enstrophy = 0.5 * np.mean(wmag**2)
        nu = 1.0 / self.config["re"]
        kappa = 1.0 / (self.config["re"] * self.config["prandtl"])
        p = self.pressure()
        nu_t, strain, strain_mag = self._les_fields(self.u_hat)
        sgs_kinetic = float(np.mean(2.0 * nu_t * np.sum(strain * strain, axis=(0, 1))))
        grad_b_sq = sum(g**2 for g in [
            self.grid.ifft(1j * self.grid.kx * self.b_hat),
            self.grid.ifft(1j * self.grid.ky * self.b_hat),
            self.grid.ifft(1j * self.grid.kz * self.b_hat),
        ])
        sgs_scalar = float(np.mean((nu_t / self.config["turbulent_prandtl"]) * grad_b_sq))
        return {
            "time": _finite(self.time),
            "kinetic_energy": _finite(0.5 * np.mean(np.sum(u**2, axis=0))),
            "enstrophy": _finite(enstrophy),
            "vorticity_max": _finite(np.max(wmag)),
            "vortex_stretching_mean": _finite(np.mean(stretching)),
            "vortex_stretching_max": _finite(np.max(stretching)),
            "viscous_dissipation": _finite(2.0 * nu * enstrophy),
            "les_enabled": float(bool(self.config["les_enabled"])),
            "eddy_viscosity_mean": _finite(np.mean(nu_t)),
            "eddy_viscosity_max": _finite(np.max(nu_t)),
            "sgs_kinetic_dissipation": _finite(sgs_kinetic),
            "sgs_buoyancy_dissipation": _finite(sgs_scalar),
            "buoyancy_variance": _finite(0.5 * np.mean(b**2)),
            "buoyancy_diffusive_dissipation": _finite(kappa * np.mean(sum(g**2 for g in [
                self.grid.ifft(1j * self.grid.kx * self.b_hat),
                self.grid.ifft(1j * self.grid.ky * self.b_hat),
                self.grid.ifft(1j * self.grid.kz * self.b_hat),
            ]))),
            "pressure_min": _finite(np.min(p)),
            "pressure_max": _finite(np.max(p)),
            "pressure_mean": _finite(np.mean(p)),
            "divergence_max": _finite(np.max(np.abs(div))),
        }

    def export_fields(self, path: Path) -> Path:
        """Export full 3-D dimensionless fields for independent visualization."""
        u = self.grid.velocity(self.u_hat)
        omega = self.grid.vorticity(self.u_hat)
        b = self.grid.ifft(self.b_hat)
        p = self.pressure()
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            path,
            x=self.grid.X, y=self.grid.Y, z=self.grid.Z,
            u=u[0], v=u[1], w=u[2],
            omega_x=omega[0], omega_y=omega[1], omega_z=omega[2],
            buoyancy=b, pressure=p,
            time=np.asarray(self.time),
            config_json=np.asarray(json.dumps(self.config, sort_keys=True)),
            units=np.asarray("dimensionless; periodic [0,2pi]^3"),
        )
        return path if path.suffix == ".npz" else path.with_suffix(path.suffix + ".npz")

    def export_dict(self) -> Dict[str, Any]:
        return {
            "model": "dimensionless incompressible Boussinesq extension",
            "config": dict(self.config),
            "geometry": _jsonable(self.geometry),
            "history": self.history,
            "limitations": [
                "constant reference density; not variable-density or compressible Navier-Stokes",
                "periodic dimensionless domain inherited from SpectralGrid",
                "buoyancy anomaly and stratification are model parameters, not observations",
                "no observed tornado wind profiles are present in the source archive; no empirical calibration",
                "optional constant-Cs Smagorinsky LES closure is a model assumption, not calibrated atmospheric turbulence",
                "not validated as a real tornado simulation",
            ],
        }


def run_grid_convergence(base_config: Dict[str, Any], grids=(8, 16, 24), steps: int = 20) -> Dict[str, Any]:
    """Run same dimensionless setup at several archive-supported resolutions."""
    results = []
    for n in grids:
        cfg = dict(base_config)
        cfg.update({"grid": int(n), "steps": int(steps)})
        sim = BoussinesqTornadoSimulation(cfg)
        sim.step(steps)
        results.append({"grid": int(n), "dt": cfg["dt"], "steps": steps, **sim.history[-1]})
    return {"study": "spatial resolution sensitivity; not proof of convergence", "results": results}


def run_timestep_convergence(base_config: Dict[str, Any], dts=(0.01, 0.005, 0.0025), steps: int = 20) -> Dict[str, Any]:
    """Compare fixed physical end time with different RK2 time steps."""
    end_time = float(base_config.get("dt", 0.005)) * int(steps)
    results = []
    for dt in dts:
        count = int(round(end_time / float(dt)))
        cfg = dict(base_config)
        cfg.update({"dt": float(dt), "steps": count})
        sim = BoussinesqTornadoSimulation(cfg)
        sim.step(count)
        results.append({"dt": float(dt), "steps": count, **sim.history[-1]})
    return {"study": "time-step sensitivity at fixed final time; not proof of convergence", "final_time": end_time, "results": results}


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(8, 16, 24, 32), default=16)
    parser.add_argument("--steps", type=int, default=100)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--re", type=float, default=400.0)
    parser.add_argument("--prandtl", type=float, default=0.71)
    parser.add_argument("--n2", type=float, default=0.25)
    parser.add_argument("--les", action="store_true", help="enable constant-Cs Smagorinsky LES closure")
    parser.add_argument("--smagorinsky-cs", type=float, default=0.16)
    parser.add_argument("--turbulent-prandtl", type=float, default=0.7)
    parser.add_argument("--output", type=Path, default=Path("data/boussinesq_run.json"))
    parser.add_argument("--field-output", type=Path, default=Path("data/boussinesq_fields.npz"))
    args = parser.parse_args()
    cfg = vars(args).copy()
    cfg["les_enabled"] = cfg.pop("les")
    output = cfg.pop("output")
    field_output = cfg.pop("field_output")
    sim = BoussinesqTornadoSimulation(cfg)
    sim.step(args.steps)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(sim.export_dict(), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    field_path = sim.export_fields(field_output)
    print(json.dumps({"output": str(output), "fields": str(field_path), "final": sim.history[-1]}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
