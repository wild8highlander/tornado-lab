"""Phi-Gyre research laboratory — spectral Navier--Stokes core.

The numerical core is a pseudo-spectral approximation of the three-dimensional
incompressible Navier--Stokes equations on a periodic box.  It includes
analytical validation modes (Taylor--Green and ABC/Beltrami flow), diagnostics,
and export.  The default phi seed remains a reduced modelling choice, not a
validated tornado solution.

Coordinate convention
---------------------
The vertical tornado axis is z.  The domain is [0, 2*pi]^3 and all fields are
periodic.  The phi-attractor initial condition is an explicit, reduced 3-D parameterization
inspired by the monograph: four vortex tubes on two coaxial parabolic branches,
with the symmetric circulations 13, 13, 21, 21 and R1/R2 = phi.  It is not the
monograph's two-dimensional point-vortex trajectory and is not a validated
tornado model.  The source does not specify a unique 3-D seed, so this
parameterization is documented as a modelling choice rather than a reproduction
of a missing code.
"""
from __future__ import annotations

import csv
import io
import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0
# A symmetric a*a*b*b row from the monograph's Table 2.  The repeated
# values are intentional: the reduced zero-drift family requires Gamma_A=Gamma_B
# and Gamma_C=Gamma_D.  This is still only a 3-D initial-condition choice.
FIBONACCI = (13.0, 13.0, 21.0, 21.0)
THETA_B = math.asin(1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0)))
TWO_PI = 2.0 * math.pi

DEFAULT_CONFIG: Dict[str, Any] = {
    "grid": 16,
    "re": 400.0,
    "rossby": 1.0,
    "rotation": True,
    "theta_deg": math.degrees(THETA_B),
    "gain": 0.35,
    "mode": "gyre",  # control | gyre | pulsed
    "initial_condition": "phi",  # phi | taylor_green | abc
    "normalize_energy": True,
    "kick_every": 2,
    "gate": 0.25,
    "delta": 0.05,
    "dt": 0.025,
    "tornado_seed": 1.0,
    "circulation_scale": 0.035,
    "seed": 424242,
}


def _float(x: Any) -> float:
    """Convert numpy scalars to finite Python floats for JSON."""
    value = float(x)
    if not math.isfinite(value):
        return 0.0
    return value


def _validation_float(x: Any) -> float:
    """Keep validation failures visible instead of converting NaN to zero."""
    value = float(x)
    if not math.isfinite(value):
        raise FloatingPointError(f"non-finite analytical validation metric: {value}")
    return value


def _cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.cross(a, b, axis=0)


class SpectralGrid:
    """FFT grid and the operators shared by the solver and diagnostics."""

    def __init__(self, n: int = 16):
        n = int(n)
        if n not in (8, 16, 24, 32):
            raise ValueError("grid must be one of 8, 16, 24, 32")
        self.n = n
        self.length = TWO_PI
        x = np.linspace(0.0, self.length, n, endpoint=False)
        self.X, self.Y, self.Z = np.meshgrid(x, x, x, indexing="ij")
        k1 = np.fft.fftfreq(n, d=1.0 / n)
        self.kx, self.ky, self.kz = np.meshgrid(k1, k1, k1, indexing="ij")
        self.k2 = self.kx**2 + self.ky**2 + self.kz**2
        self.k2_safe = np.where(self.k2 == 0.0, 1.0, self.k2)
        self.kmag = np.sqrt(self.k2)
        # 2/3 dealiasing, as in the Phase-Gyre DNS protocol.
        kmax = n / 3.0
        self.dealias = (
            (np.abs(self.kx) <= kmax)
            & (np.abs(self.ky) <= kmax)
            & (np.abs(self.kz) <= kmax)
        )

    def fft(self, field: np.ndarray) -> np.ndarray:
        if field.ndim == 3:
            return np.fft.fftn(field)
        return np.fft.fftn(field, axes=(1, 2, 3))

    def ifft(self, field: np.ndarray) -> np.ndarray:
        if field.ndim == 3:
            return np.fft.ifftn(field).real
        return np.fft.ifftn(field, axes=(1, 2, 3)).real

    def project(self, u_hat: np.ndarray) -> np.ndarray:
        """Leray projection in Fourier space, including the dealiasing mask."""
        out = np.array(u_hat, dtype=np.complex128, copy=True)
        dot = self.kx * out[0] + self.ky * out[1] + self.kz * out[2]
        inv = 1.0 / self.k2_safe
        out[0] -= self.kx * dot * inv
        out[1] -= self.ky * dot * inv
        out[2] -= self.kz * dot * inv
        out[:, 0, 0, 0] = 0.0
        out *= self.dealias[None, ...]
        return out

    def curl_hat(self, u_hat: np.ndarray) -> np.ndarray:
        """omega_hat = i k cross u_hat."""
        w_hat = np.empty_like(u_hat)
        w_hat[0] = 1j * (self.ky * u_hat[2] - self.kz * u_hat[1])
        w_hat[1] = 1j * (self.kz * u_hat[0] - self.kx * u_hat[2])
        w_hat[2] = 1j * (self.kx * u_hat[1] - self.ky * u_hat[0])
        return w_hat

    def velocity(self, u_hat: np.ndarray) -> np.ndarray:
        return self.ifft(u_hat)

    def vorticity(self, u_hat: np.ndarray) -> np.ndarray:
        return self.ifft(self.curl_hat(u_hat))

    def divergence(self, u_hat: np.ndarray) -> np.ndarray:
        div_hat = 1j * (self.kx * u_hat[0] + self.ky * u_hat[1] + self.kz * u_hat[2])
        return self.ifft(div_hat)


def _periodic_delta(coord: np.ndarray, center: float) -> np.ndarray:
    return (coord - center + math.pi) % TWO_PI - math.pi


def phi_geometry() -> Dict[str, Any]:
    """Return the explicit geometry used for the four-vortex seed.

    Each branch is a parabola in a vertical meridian plane.  The inner and
    outer branches have characteristic radii R1 and R2=R1/phi, so the
    monograph convention rho=R1/R2=phi is respected.  Two points at opposite
    axial stations are placed on each branch.  This is an intentional,
    reproducible reduced 3-D interpretation, not the monograph's 2-D rectangle.
    """
    cx = cy = cz = math.pi
    # R1 and R2 are the radii at the two sampled stations t=+-1.  Choosing
    # the branch intercept as R-a makes the sampled ratio exactly phi.
    r1 = 0.72
    r2 = r1 / PHI
    h = 0.72
    # The two branches lie in perpendicular meridian planes.  The axial
    # stations are z=cz-h and z=cz+h; the radial offset is r+a*t^2.
    a = 0.12
    centers = np.array(
        [
            [cx + r1, cy, cz - h],
            [cx - r1, cy, cz + h],
            [cx, cy + r2, cz - h],
            [cx, cy - r2, cz + h],
        ],
        dtype=np.float64,
    )
    axes = np.array(
        [
            [0.16, 0.0, 1.0],
            [-0.16, 0.0, 1.0],
            [0.0, 0.16, 1.0],
            [0.0, -0.16, 1.0],
        ],
        dtype=np.float64,
    )
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    return {
        "centers": centers,
        "axes": axes,
        "radii": [r1, r2],
        # Keep the legacy key for existing clients, but expose both directions
        # explicitly so R2/R1 cannot be confused with the monograph's rho.
        "ratio": r2 / r1,
        "R1_over_R2": r1 / r2,
        "R2_over_R1": r2 / r1,
        "monograph_rho": r1 / r2,
        "circulations": list(FIBONACCI),
        "phi": PHI,
        "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
    }


def initial_phi_field(
    grid: SpectralGrid,
    circulation_scale: float = 0.035,
    tornado_seed: float = 1.0,
    seed: int = 424242,
    normalize_energy: bool = True,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Construct a divergence-free four-vortex phi-attractor seed.

    A localized Biot--Savart-like swirl is used for each vortex tube.  The
    resulting field is FFT-projected, so the discrete initial state satisfies
    the same incompressibility constraint as every later state.
    """
    geometry = phi_geometry()
    centers = geometry["centers"]
    axes = geometry["axes"]
    circulations = np.asarray(FIBONACCI, dtype=np.float64) * float(circulation_scale)
    u = np.zeros((3, grid.n, grid.n, grid.n), dtype=np.float64)
    X, Y, Z = grid.X, grid.Y, grid.Z

    for j, (center, axis, gamma) in enumerate(zip(centers, axes, circulations)):
        dx = _periodic_delta(X, float(center[0]))
        dy = _periodic_delta(Y, float(center[1]))
        dz = _periodic_delta(Z, float(center[2]))
        r = np.stack((dx, dy, dz), axis=0)
        axial = np.sum(r * axis[:, None, None, None], axis=0)
        r_perp = r - axial[None, ...] * axis[:, None, None, None]
        r2_perp = np.sum(r_perp**2, axis=0)
        core = 0.25 + 0.025 * j
        length = 1.15
        envelope = np.exp(-(axial**2) / (2.0 * length**2))
        # axis cross r_perp gives a localized azimuthal velocity around the tube.
        swirl = _cross(axis[:, None, None, None] * np.ones_like(r), r_perp)
        factor = gamma / (TWO_PI * (r2_perp + core**2)) * envelope
        u += swirl * factor[None, ...]
        # A small axial component makes the tubes read as a tornado-like
        # vertical structure without adding another point vortex.
        axial_flow = 0.055 * gamma * np.exp(-r2_perp / (2.0 * core**2)) * envelope
        u += axis[:, None, None, None] * axial_flow[None, ...]

    # Optional central tornado seed.  It is a visualization/initial-condition
    # knob, not an extra hidden point vortex in the phi-attractor geometry.
    if abs(tornado_seed) > 1e-12:
        dx = _periodic_delta(X, math.pi)
        dy = _periodic_delta(Y, math.pi)
        r2 = dx**2 + dy**2
        vertical = np.exp(-(((Z - math.pi) / 1.65) ** 2))
        gamma_t = 18.0 * float(circulation_scale) * float(tornado_seed)
        core2 = 0.38**2
        swirl_factor = gamma_t / (TWO_PI * (r2 + core2)) * vertical
        u[0] += -dy * swirl_factor
        u[1] += dx * swirl_factor
        updraft = 0.16 * float(tornado_seed) * np.exp(-r2 / (2.0 * 0.48**2))
        updraft *= np.cos((Z - math.pi) * 0.8)
        u[2] += updraft

    # Small deterministic 3-D perturbation prevents a perfectly symmetric,
    # stationary initial state and excites vortex stretching.
    rng = np.random.default_rng(int(seed))
    phase = float(rng.uniform(0.0, TWO_PI))
    perturbation = 0.025
    u[0] += perturbation * np.sin(2.0 * Y + phase) * np.cos(Z)
    u[1] += perturbation * np.sin(2.0 * X - phase) * np.sin(Z)
    u[2] += 0.6 * perturbation * np.cos(2.0 * X) * np.sin(2.0 * Y + phase)

    u_hat = grid.fft(u)
    u_hat = grid.project(u_hat)
    # Normalize only when requested.  Analytical validation runs must retain
    # the amplitude of their known exact solution unless they explicitly ask
    # for a rescaled initial condition.
    u_phys = grid.velocity(u_hat)
    energy = 0.5 * float(np.mean(np.sum(u_phys**2, axis=0)))
    if normalize_energy and energy > 1e-14:
        u_hat *= math.sqrt(0.50 / energy)
        energy = 0.50
    geometry["initial_energy"] = float(energy)
    geometry["circulation_scale"] = float(circulation_scale)
    geometry["tornado_seed"] = float(tornado_seed)
    return u_hat, geometry


def _finish_analytical_field(
    grid: SpectralGrid,
    field: np.ndarray,
    kind: str,
    description: str,
    normalize_energy: bool,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Project an analytical initial field and attach explicit provenance."""
    u_hat = grid.project(grid.fft(field))
    u_phys = grid.velocity(u_hat)
    energy = 0.5 * float(np.mean(np.sum(u_phys**2, axis=0)))
    if normalize_energy and energy > 1e-14:
        u_hat *= math.sqrt(0.50 / energy)
        energy = 0.50
    geometry: Dict[str, Any] = {
        "initial_condition": kind,
        "description": description,
        "centers": np.empty((0, 3), dtype=np.float64),
        "axes": np.empty((0, 3), dtype=np.float64),
        "radii": [],
        "circulations": [],
        "phi": PHI,
        "parameterization": "analytical validation field; not a phi-attractor seed",
        "initial_energy": float(energy),
    }
    return u_hat, geometry


def initial_taylor_green_field(
    grid: SpectralGrid, normalize_energy: bool = False
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Exact planar Taylor--Green vortex embedded in a periodic 3-D box.

    With nu=1/Re and F(t)=exp(-2*nu*t), the exact velocity is
      u=cos(x)sin(y)F, v=-sin(x)cos(y)F, w=0.
    It is independent of z.  This validates the 3-D solver in an invariant
    planar subspace; it is not a closed-form solution of general 3-D TG flow.
    """
    x, y = grid.X, grid.Y
    field = np.zeros((3, grid.n, grid.n, grid.n), dtype=np.float64)
    field[0] = np.cos(x) * np.sin(y)
    field[1] = -np.sin(x) * np.cos(y)
    return _finish_analytical_field(
        grid, field, "taylor_green",
        "Exact planar Taylor-Green solution embedded in 3D; z-independent, w=0.",
        normalize_energy,
    )


def initial_abc_field(
    grid: SpectralGrid, normalize_energy: bool = False
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Exact three-dimensional ABC/Beltrami flow with unit wavenumber.

    u=(A sin z+C cos y, B sin x+A cos z, C sin y+B cos x).
    For these constants curl(u)=u and (u.grad)u=grad(|u|^2/2), so the
    viscous Navier--Stokes solution is u(t)=exp(-nu*t)u(0), up to pressure.
    Unequal A,B,C make this a nontrivial fully three-dimensional test.
    """
    a, b, c = 1.0, 0.7, 0.4
    x, y, z = grid.X, grid.Y, grid.Z
    field = np.zeros((3, grid.n, grid.n, grid.n), dtype=np.float64)
    field[0] = a * np.sin(z) + c * np.cos(y)
    field[1] = b * np.sin(x) + a * np.cos(z)
    field[2] = c * np.sin(y) + b * np.cos(x)
    return _finish_analytical_field(
        grid, field, "abc",
        "Exact 3D ABC/Beltrami flow; curl(u)=u and viscous decay exp(-nu*t).",
        normalize_energy,
    )


def rodrigues_gyre_kick(
    grid: SpectralGrid,
    u_hat: np.ndarray,
    theta: float,
    gain: float,
    gate_threshold: float,
    delta_fraction: float,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """Apply B_theta around the local vorticity axis, then Leray-project.

    B_theta[u] = u + sin(theta_eff) (n x u_perp)
                     - (1-cos(theta_eff)) u_perp,
    n = omega / sqrt(|omega|^2+delta^2),  u_perp = u-(u.n)n.

    The regularized angle and an intensity gate avoid the omega=0 singularity.
    Projection is necessary because a pointwise rotation of a general vector
    field does not, by itself, preserve discrete incompressibility.
    """
    u = grid.velocity(u_hat)
    w = grid.vorticity(u_hat)
    wmag = np.sqrt(np.sum(w**2, axis=0))
    wrms = max(float(np.sqrt(np.mean(wmag**2))), 1e-10)
    delta = max(float(delta_fraction) * wrms, 1e-10)
    denominator = np.sqrt(wmag**2 + delta**2)
    n = w / denominator[None, ...]
    u_parallel = np.sum(u * n, axis=0)[None, ...] * n
    u_perp = u - u_parallel

    # Gate is relative to the current RMS vorticity; high-vorticity tubes are
    # affected first, while the regularizer keeps weak-vorticity regions smooth.
    gate = np.clip((wmag - float(gate_threshold) * wrms) / wrms, 0.0, 1.0)
    regularizer = wmag / denominator
    theta_eff = float(theta) * float(gain) * gate * regularizer
    sin_t = np.sin(theta_eff)
    cos_t = np.cos(theta_eff)
    rotated = u + _cross(n, u_perp) * sin_t[None, ...] - u_perp * (1.0 - cos_t)[None, ...]

    before = 0.5 * float(np.mean(np.sum(u**2, axis=0)))
    raw_after = 0.5 * float(np.mean(np.sum(rotated**2, axis=0)))
    rotated_hat = grid.project(grid.fft(rotated))
    projected = grid.velocity(rotated_hat)
    projected_after = 0.5 * float(np.mean(np.sum(projected**2, axis=0)))
    info = {
        "gyre_raw_energy_delta": raw_after - before,
        "gyre_projection_energy_delta": projected_after - raw_after,
        "gyre_total_energy_delta": projected_after - before,
        "gyre_mean_angle": float(np.mean(theta_eff)),
        "gyre_max_angle": float(np.max(theta_eff)),
    }
    return rotated_hat, info


def _sample_periodic(field: np.ndarray, positions: np.ndarray, length: float) -> np.ndarray:
    """Trilinear periodic sampling of a (3,N,N,N) field at (n,3) positions."""
    n_grid = field.shape[1]
    q = positions / length * n_grid
    i0 = np.floor(q).astype(np.int64)
    frac = q - i0
    i0 %= n_grid
    i1 = (i0 + 1) % n_grid
    out = np.zeros((3, positions.shape[0]), dtype=np.float64)
    # Eight corners; advanced indexing keeps this vectorized over particles.
    for dx in (0, 1):
        wx = frac[:, 0] if dx else 1.0 - frac[:, 0]
        ix = i1[:, 0] if dx else i0[:, 0]
        for dy in (0, 1):
            wy = frac[:, 1] if dy else 1.0 - frac[:, 1]
            iy = i1[:, 1] if dy else i0[:, 1]
            for dz in (0, 1):
                wz = frac[:, 2] if dz else 1.0 - frac[:, 2]
                iz = i1[:, 2] if dz else i0[:, 2]
                out += field[:, ix, iy, iz] * (wx * wy * wz)[None, :]
    return out


class TornadoSimulation:
    """Stateful simulation used by both the HTTP API and the CLI."""

    def __init__(self, config: Optional[Dict[str, Any]] = None):
        self.config: Dict[str, Any] = dict(DEFAULT_CONFIG)
        self.history: List[Dict[str, float]] = []
        self.geometry: Dict[str, Any] = {}
        self.particles = np.empty((0, 3), dtype=np.float64)
        self.rng = np.random.default_rng(int(self.config["seed"]))
        self.reset(config or {})

    def reset(self, config: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        if config:
            unknown = set(config) - set(DEFAULT_CONFIG)
            if unknown:
                raise ValueError(f"unknown configuration keys: {sorted(unknown)}")
            self.config.update(config)
        # Normalize and validate values at the boundary.
        self.config["grid"] = int(self.config["grid"])
        self.config["re"] = max(float(self.config["re"]), 1.0)
        self.config["rossby"] = max(float(self.config["rossby"]), 0.05)
        self.config["theta_deg"] = float(self.config["theta_deg"])
        self.config["gain"] = min(max(float(self.config["gain"]), 0.0), 1.0)
        self.config["gate"] = min(max(float(self.config["gate"]), 0.0), 2.0)
        self.config["delta"] = max(float(self.config["delta"]), 0.001)
        self.config["dt"] = min(max(float(self.config["dt"]), 0.001), 0.08)
        self.config["kick_every"] = max(int(self.config["kick_every"]), 1)
        self.config["mode"] = str(self.config["mode"])
        if self.config["mode"] not in ("control", "gyre", "pulsed"):
            raise ValueError("mode must be control, gyre or pulsed")
        self.config["initial_condition"] = str(self.config["initial_condition"])
        if self.config["initial_condition"] not in ("phi", "taylor_green", "abc"):
            raise ValueError("initial_condition must be phi, taylor_green or abc")
        self.config["normalize_energy"] = bool(self.config["normalize_energy"])
        self.config["rotation"] = bool(self.config["rotation"])
        if self.config["initial_condition"] != "phi" and (
            self.config["mode"] != "control" or self.config["rotation"]
        ):
            raise ValueError("analytical validation requires mode=control and rotation=False")
        self.grid = SpectralGrid(self.config["grid"])
        if self.config["initial_condition"] == "phi":
            self.u_hat, self.geometry = initial_phi_field(
                self.grid,
                circulation_scale=float(self.config["circulation_scale"]),
                tornado_seed=float(self.config["tornado_seed"]),
                seed=int(self.config["seed"]),
                normalize_energy=self.config["normalize_energy"],
            )
        elif self.config["initial_condition"] == "taylor_green":
            self.u_hat, self.geometry = initial_taylor_green_field(
                self.grid, normalize_energy=self.config["normalize_energy"]
            )
        else:
            self.u_hat, self.geometry = initial_abc_field(
                self.grid, normalize_energy=self.config["normalize_energy"]
            )
        self.time = 0.0
        self.step_count = 0
        self.bkm_integral = 0.0
        self.previous_vorticity_max = self._vorticity_max(self.u_hat)
        self.last_gyre: Dict[str, float] = {}
        self.gyre_cumulative_energy_delta = 0.0
        self.gyre_kick_count = 0
        self.gyre_angle_sum = 0.0
        self.validation_history: List[Dict[str, float]] = []
        self.last_validation: Dict[str, float] = {}
        self.analytical = self._make_analytical_metadata()
        self.rng = np.random.default_rng(int(self.config["seed"]))
        self.particles = self._make_particles(600)
        self.history = []
        self._record({})
        return self.state()

    def _make_analytical_metadata(self) -> Optional[Dict[str, Any]]:
        """Store exact initial fields privately for scalar validation metrics."""
        kind = self.config["initial_condition"]
        if kind == "phi":
            return None
        u0 = self.grid.velocity(self.u_hat)
        w0 = self.grid.vorticity(self.u_hat)
        # Taylor--Green has |k|^2=2 in its planar subspace; ABC has |k|=1.
        rate = (2.0 if kind == "taylor_green" else 1.0) / float(self.config["re"])
        return {
            "kind": kind,
            "description": self.geometry.get("description", kind),
            "velocity_decay_rate": rate,
            "initial_energy": 0.5 * float(np.mean(np.sum(u0**2, axis=0))),
            "initial_enstrophy": 0.5 * float(np.mean(np.sum(w0**2, axis=0))),
            "_u0": u0,
            "_w0": w0,
        }

    def _validation_record(self) -> Optional[Dict[str, float]]:
        """Compare the current state with the known analytical solution."""
        if self.analytical is None:
            return None
        rate = float(self.analytical["velocity_decay_rate"])
        factor = math.exp(-rate * self.time)
        exact_u = self.analytical["_u0"] * factor
        exact_w = self.analytical["_w0"] * factor
        u = self.grid.velocity(self.u_hat)
        w = self.grid.vorticity(self.u_hat)
        exact_energy = float(self.analytical["initial_energy"]) * factor**2
        exact_enstrophy = float(self.analytical["initial_enstrophy"]) * factor**2
        energy = 0.5 * float(np.mean(np.sum(u**2, axis=0)))
        enstrophy = 0.5 * float(np.mean(np.sum(w**2, axis=0)))
        difference = u - exact_u
        exact_rms = math.sqrt(max(float(np.mean(np.sum(exact_u**2, axis=0))), 1e-30))
        return {
            "time": _validation_float(self.time),
            "decay_factor": _validation_float(factor),
            "exact_energy": _validation_float(exact_energy),
            "exact_enstrophy": _validation_float(exact_enstrophy),
            "exact_dissipation": _validation_float(2.0 * rate * exact_energy),
            "energy_rel_error": _validation_float(abs(energy - exact_energy) / max(exact_energy, 1e-30)),
            "enstrophy_rel_error": _validation_float(abs(enstrophy - exact_enstrophy) / max(exact_enstrophy, 1e-30)),
            "velocity_l2_rel_error": _validation_float(math.sqrt(float(np.mean(np.sum(difference**2, axis=0)))) / exact_rms),
            "velocity_max_abs_error": _validation_float(np.max(np.abs(difference))),
        }

    def _vorticity_max(self, u_hat: np.ndarray) -> float:
        w = self.grid.vorticity(u_hat)
        return float(np.max(np.sqrt(np.sum(w**2, axis=0))))

    def _make_particles(self, count: int) -> np.ndarray:
        rng = self.rng
        p = np.empty((count, 3), dtype=np.float64)
        n_tornado = int(count * 0.72)
        # Most tracers form a visible vertical tornado column; the remainder
        # seed the four Fibonacci vortex tubes.
        # Spread tracers through the whole vertical column.  A height-dependent
        # radius and an azimuthal phase give the initial tracer cloud a
        # helical, funnel-like shape instead of a uniform cylinder.
        z = np.clip(rng.normal(math.pi, 1.65, n_tornado), 0.05, TWO_PI - 0.05)
        height = (z - 0.05) / (TWO_PI - 0.10)
        radius = rng.uniform(0.12, 2.15, n_tornado) * (0.55 + 0.75 * height)
        angle = rng.uniform(0.0, TWO_PI, n_tornado) + 3.5 * (z / math.pi)
        p[:n_tornado, 0] = (math.pi + radius * np.cos(angle)) % TWO_PI
        p[:n_tornado, 1] = (math.pi + radius * np.sin(angle)) % TWO_PI
        p[:n_tornado, 2] = z
        centers = self.geometry["centers"]
        if len(centers) == 0:
            # Analytical validation fields have no phi vortex anchors.
            p[n_tornado:] = rng.uniform(0.0, TWO_PI, (count - n_tornado, 3))
            return p
        for i in range(n_tornado, count):
            center = centers[i % len(centers)]
            p[i] = (center + rng.normal(0.0, 0.28, 3)) % TWO_PI
        return p

    def _respawn_particles(self, fraction: float = 0.08) -> None:
        count = max(1, int(len(self.particles) * fraction))
        indices = self.rng.choice(len(self.particles), size=count, replace=False)
        fresh = self._make_particles(count)
        self.particles[indices] = fresh

    def _gyre_active(self) -> bool:
        mode = self.config["mode"]
        if mode == "control" or float(self.config["gain"]) <= 0.0:
            return False
        if mode == "gyre":
            return True
        # The pulsed protocol uses the same time window as the source atlas.
        return 0.75 <= self.time <= 2.15

    def _rhs(self, u_hat: np.ndarray) -> np.ndarray:
        u = self.grid.velocity(u_hat)
        w = self.grid.vorticity(u_hat)
        # Rotational form: (u.grad)u = grad(|u|^2/2) - u cross omega.
        # The gradient is absorbed into pressure, hence the minus sign here.
        nonlinear = -_cross(u, w)
        if bool(self.config["rotation"]):
            f = 1.0 / float(self.config["rossby"])
            # -f (z_hat cross u) = (f*v, -f*u, 0)
            nonlinear[0] += f * u[1]
            nonlinear[1] -= f * u[0]
        nu = 1.0 / float(self.config["re"])
        rhs_hat = self.grid.fft(nonlinear) - nu * self.grid.k2[None, ...] * u_hat
        return self.grid.project(rhs_hat)

    def _record(self, gyre_info: Dict[str, float]) -> None:
        u = self.grid.velocity(self.u_hat)
        w = self.grid.vorticity(self.u_hat)
        wmag = np.sqrt(np.sum(w**2, axis=0))
        energy = 0.5 * float(np.mean(np.sum(u**2, axis=0)))
        enstrophy = 0.5 * float(np.mean(np.sum(w**2, axis=0)))
        vorticity_max = float(np.max(wmag))
        if self.step_count > 0:
            self.bkm_integral += 0.5 * (self.previous_vorticity_max + vorticity_max) * float(self.config["dt"])
        self.previous_vorticity_max = vorticity_max
        div = self.grid.divergence(self.u_hat)
        divergence_max = float(np.max(np.abs(div)))
        record: Dict[str, float] = {
            "time": _float(self.time),
            "step": int(self.step_count),
            "energy": _float(energy),
            "enstrophy": _float(enstrophy),
            "vorticity_max": _float(vorticity_max),
            "bkm_integral": _float(self.bkm_integral),
            "dissipation": _float((1.0 / float(self.config["re"])) * np.mean(np.sum(w**2, axis=0))),
            "divergence_max": _float(divergence_max),
            "gyre_raw_energy_delta": _float(gyre_info.get("gyre_raw_energy_delta", 0.0)),
            "gyre_projection_energy_delta": _float(gyre_info.get("gyre_projection_energy_delta", 0.0)),
            "gyre_total_energy_delta": _float(gyre_info.get("gyre_total_energy_delta", 0.0)),
            "gyre_cumulative_energy_delta": _float(self.gyre_cumulative_energy_delta),
            "gyre_kick_count": int(self.gyre_kick_count),
            "gyre_mean_angle": _float(gyre_info.get("gyre_mean_angle", 0.0)),
            "gyre_average_angle": _float(self.gyre_angle_sum / self.gyre_kick_count) if self.gyre_kick_count else 0.0,
        }
        self.last_gyre = gyre_info
        self.history.append(record)
        validation = self._validation_record()
        if validation is not None:
            self.last_validation = validation
            self.validation_history.append(validation)
            if len(self.validation_history) > 4000:
                self.validation_history = self.validation_history[-4000:]
        # Keep memory bounded during long browser sessions.  The CSV export
        # contains the retained history; the CLI can request a full run instead.
        if len(self.history) > 4000:
            self.history = self.history[-4000:]

    def _advance_particles(self, dt: float) -> None:
        if len(self.particles) == 0:
            return
        u = self.grid.velocity(self.u_hat)
        k1 = _sample_periodic(u, self.particles, self.grid.length)
        p1 = (self.particles + 0.5 * dt * k1.T) % self.grid.length
        k2 = _sample_periodic(u, p1, self.grid.length)
        self.particles = (self.particles + dt * k2.T) % self.grid.length
        if self.step_count % 45 == 0:
            self._respawn_particles()

    def step_once(self) -> Dict[str, Any]:
        dt = float(self.config["dt"])
        k1 = self._rhs(self.u_hat)
        predicted = self.grid.project(self.u_hat + dt * k1)
        k2 = self._rhs(predicted)
        new_hat = self.grid.project(self.u_hat + 0.5 * dt * (k1 + k2))
        gyre_info: Dict[str, float] = {}
        if self._gyre_active() and self.step_count % int(self.config["kick_every"]) == 0:
            new_hat, gyre_info = rodrigues_gyre_kick(
                self.grid,
                new_hat,
                theta=math.radians(float(self.config["theta_deg"])),
                gain=float(self.config["gain"]),
                gate_threshold=float(self.config["gate"]),
                delta_fraction=float(self.config["delta"]),
            )
            self.gyre_cumulative_energy_delta += float(gyre_info.get("gyre_total_energy_delta", 0.0))
            self.gyre_kick_count += 1
            self.gyre_angle_sum += float(gyre_info.get("gyre_mean_angle", 0.0))
        self.u_hat = new_hat
        self.time += dt
        self.step_count += 1
        self._record(gyre_info)
        self._advance_particles(dt)
        return self.state()

    def step(self, steps: int = 1) -> Dict[str, Any]:
        steps = min(max(int(steps), 1), 30)
        for _ in range(steps):
            self.step_once()
        return self.state()

    def _field_views(self) -> Dict[str, Any]:
        u = self.grid.velocity(self.u_hat)
        w = self.grid.vorticity(self.u_hat)
        wmag = np.sqrt(np.sum(w**2, axis=0))
        # A mid-height slice and a small volume are enough for the browser;
        # the full fields remain available in the Python core and CLI export.
        mid = self.grid.n // 2
        slice_z = w[2, :, :, mid]
        stride = max(1, self.grid.n // 12)
        volume = wmag[::stride, ::stride, ::stride]
        speed = np.sqrt(np.sum(u**2, axis=0))
        return {
            "slice": np.round(slice_z, 6).tolist(),
            "volume": np.round(volume, 6).tolist(),
            "speed_max": _float(np.max(speed)),
            "vorticity_max": _float(np.max(wmag)),
        }

    def state(self) -> Dict[str, Any]:
        latest = self.history[-1] if self.history else {}
        # History is downsampled for the browser chart; export uses all retained
        # records.  300 points is ample for a responsive dashboard.
        history = self.history[-300:]
        particles = (self.particles / self.grid.length).round(6).tolist()
        geometry = dict(self.geometry)
        geometry["centers"] = (self.geometry["centers"] / self.grid.length).round(6).tolist()
        geometry["axes"] = self.geometry["axes"].round(6).tolist()
        geometry["radii"] = [_float(x) for x in self.geometry["radii"]]
        geometry["circulations"] = [_float(x) for x in self.geometry["circulations"]]
        return {
            "config": dict(self.config),
            "metrics": latest,
            "history": history,
            "particles": particles,
            "fields": self._field_views(),
            "geometry": geometry,
            "validation": {
                "kind": self.config["initial_condition"],
                "description": self.geometry.get("description", "phi reduced seed"),
                "current": self.last_validation or None,
                "history": self.validation_history[-300:],
            },
            "fibonacci": {
                "values": list(FIBONACCI),
                "ratios": [FIBONACCI[i + 1] / FIBONACCI[i] for i in range(len(FIBONACCI) - 1)],
                "layer_ratio_G2_over_G1": FIBONACCI[2] / FIBONACCI[0],
                "monograph_rho_R1_over_R2": PHI,
                "phi": PHI,
                "theta_b_deg": math.degrees(THETA_B),
            },
            "scheme": {
                "name": "pseudo-spectral incompressible Navier–Stokes",
                "grid": f"{self.grid.n}^3",
                "time_integrator": "Heun RK2",
                "dealiasing": "2/3",
                "projection": "Leray",
                "nonlinear_form": "rotational: -u cross omega + pressure gradient",
                "gyre": "Rodrigues B_theta + Leray projection",
            },
        }

    def history_csv(self) -> str:
        if not self.history:
            return ""
        output = io.StringIO()
        writer = csv.DictWriter(output, fieldnames=list(self.history[0].keys()))
        writer.writeheader()
        writer.writerows(self.history)
        return output.getvalue()

    def export_dict(self) -> Dict[str, Any]:
        return {
            "config": dict(self.config),
            "geometry": self.state()["geometry"],
            "history": self.history,
            "scheme": self.state()["scheme"],
            "validation": self.state()["validation"],
            "validation_history": self.validation_history,
            "notice": "Spectral research prototype with analytical validation modes; not a validated real-tornado forecast.",
        }


def run_cli(args: Dict[str, Any]) -> Dict[str, Any]:
    """Small programmatic entry point used by run_experiment.py."""
    config = {key: value for key, value in args.items() if key in DEFAULT_CONFIG}
    simulation = TornadoSimulation(config)
    simulation.step(int(args.get("steps", 100)))
    return simulation.export_dict()
