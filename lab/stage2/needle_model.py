"""Stage 8 reduced-order vortex-filament model for three coexisting needle classes.

This is a Lagrangian regularized-Biot--Savart research model, not a replacement
for the repository's Navier--Stokes solvers. All coordinates and circulations
are dimensionless unless a future explicit SI mapping is supplied.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Sequence, Tuple
import math
import numpy as np

TWO_PI = 2.0 * math.pi


@dataclass(frozen=True)
class NeedleConfig:
    box_length: float = TWO_PI
    transverse_diameter: float = math.pi / 1200.0
    needle_length: float = math.pi / 30.0
    core_radius_factor: float = 0.5
    axial_count_per_class: int = 6
    points_per_loop: int = 64
    kelvin_points: int = 768
    kelvin_amplitude_factor: float = 0.5
    circulation_filament: float = 1.0e-4
    circulation_subvortex: float = 8.0e-5
    circulation_kelvin: float = 1.0e-4
    viscosity: float = 2.0e-6

    @property
    def core_radius(self) -> float:
        return self.core_radius_factor * self.transverse_diameter


@dataclass
class Filament:
    name: str
    kind: str
    points: np.ndarray
    circulation: float

    def validate(self) -> None:
        if self.points.ndim != 2 or self.points.shape[1] != 3 or len(self.points) < 8:
            raise ValueError(f"{self.name}: points must have shape (N>=8, 3)")
        if not np.all(np.isfinite(self.points)) or not math.isfinite(self.circulation):
            raise ValueError(f"{self.name}: non-finite geometry or circulation")


def _wrap(points: np.ndarray, box: float) -> np.ndarray:
    return np.mod(points, box)


def _capsule_loop(center: np.ndarray, diameter: float, length: float,
                  n: int, box: float, angle: float) -> np.ndarray:
    """Closed racetrack loop: two axial legs joined by semicircular end caps."""
    r = diameter / 2.0
    n_line = max(8, n // 2)
    n_arc = max(8, n // 4)
    z0, z1 = -length / 2.0, length / 2.0
    left = np.column_stack((np.full(n_line, -r), np.zeros(n_line), np.linspace(z0, z1, n_line, endpoint=False)))
    th_top = np.linspace(math.pi, 0.0, n_arc, endpoint=False)
    top = np.column_stack((r * np.cos(th_top), np.zeros(n_arc), z1 + r * np.sin(th_top)))
    right = np.column_stack((np.full(n_line, r), np.zeros(n_line), np.linspace(z1, z0, n_line, endpoint=False)))
    th_bottom = np.linspace(0.0, -math.pi, n_arc, endpoint=False)
    bottom = np.column_stack((r * np.cos(th_bottom), np.zeros(n_arc), z0 + r * np.sin(th_bottom)))
    p = np.vstack((left, top, right, bottom))
    c, s = math.cos(angle), math.sin(angle)
    rot = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return _wrap(p @ rot.T + center, box)


def _ring(center: np.ndarray, length: float, n: int, box: float, phase: float) -> np.ndarray:
    """Circular vortex ring with circumference equal to the nominal needle length."""
    radius = length / TWO_PI
    t = np.linspace(0.0, TWO_PI, n, endpoint=False) + phase
    # Horizontal ring; its center is offset from the main vortex axis.
    p = np.column_stack((radius * np.cos(t), radius * np.sin(t), np.zeros_like(t)))
    return _wrap(p + center, box)


def _kelvin_wave_trunk(cfg: NeedleConfig, phase: float = 0.0) -> np.ndarray:
    """A periodic axial filament carrying a localized-wavelength helical Kelvin mode."""
    n = cfg.kelvin_points
    z = np.linspace(0.0, cfg.box_length, n, endpoint=False)
    amp = cfg.kelvin_amplitude_factor * cfg.transverse_diameter
    k = TWO_PI / cfg.needle_length
    x = amp * np.cos(k * z + phase)
    y = amp * np.sin(k * z + phase)
    return _wrap(np.column_stack((x, y, z)), cfg.box_length)


def build_tornado_ensemble(cfg: NeedleConfig = NeedleConfig(),
                           mix: Dict[str, float] | None = None,
                           phase: float = 0.0) -> List[Filament]:
    """Build all three needle classes, distributed uniformly along the trunk.

    ``mix`` scales class circulation magnitudes; it never removes a class.
    This encodes the user's working hypothesis that different tornadoes can
    contain all three structures in different proportions.
    """
    if mix is None:
        mix = {"filament": 1.0, "subvortex": 1.0, "kelvin": 1.0}
    required = ("filament", "subvortex", "kelvin")
    if any(k not in mix or not math.isfinite(float(mix[k])) or float(mix[k]) <= 0.0 for k in required):
        raise ValueError("mix must contain positive finite weights for filament, subvortex and kelvin")
    if cfg.transverse_diameter <= 0 or cfg.needle_length <= 0 or cfg.box_length <= 0:
        raise ValueError("all geometric scales must be positive")
    if cfg.needle_length >= cfg.box_length:
        raise ValueError("needle_length must be smaller than the periodic box")

    out: List[Filament] = []
    count = cfg.axial_count_per_class
    for i in range(count):
        zc = (i + 0.5) * cfg.box_length / count
        theta = TWO_PI * i / count + phase
        radial = 0.22 * cfg.box_length
        center = np.array([radial * math.cos(theta), radial * math.sin(theta), zc])
        p = _capsule_loop(center, cfg.transverse_diameter, cfg.needle_length,
                          cfg.points_per_loop, cfg.box_length, theta)
        out.append(Filament(f"axial_filament_{i:02d}", "filament", p,
                            cfg.circulation_filament * float(mix["filament"])))

        # A compact ring is placed at a staggered azimuth but at the same
        # uniformly spaced axial station.
        theta2 = theta + math.pi / count
        ring_center = np.array([radial * math.cos(theta2), radial * math.sin(theta2), zc])
        p2 = _ring(ring_center, cfg.needle_length, cfg.points_per_loop,
                   cfg.box_length, phase + 0.17 * i)
        out.append(Filament(f"subvortex_ring_{i:02d}", "subvortex", p2,
                            cfg.circulation_subvortex * float(mix["subvortex"])))

    trunk = _kelvin_wave_trunk(cfg, phase)
    out.append(Filament("kelvin_wave_trunk", "kelvin", trunk,
                        cfg.circulation_kelvin * float(mix["kelvin"])))
    for f in out:
        f.validate()
    return out


def _segment_data(filaments: Sequence[Filament], box: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    mids, dls, gammas = [], [], []
    for f in filaments:
        p = f.points
        nxt = np.roll(p, -1, axis=0)
        dl = nxt - p
        dl -= box * np.round(dl / box)
        mid = _wrap(p + 0.5 * dl, box)
        mids.append(mid)
        dls.append(dl)
        gammas.append(np.full(len(p), f.circulation, dtype=float))
    return np.vstack(mids), np.vstack(dls), np.concatenate(gammas)


def induced_velocity(filaments: Sequence[Filament], core_radius: float,
                      box_length: float = TWO_PI, chunk_size: int = 96) -> List[np.ndarray]:
    """Regularized periodic-minimum-image Biot--Savart velocity at filament nodes.

    Uses a Rosenhead--Moore core regularization. This is a reduced-order
    filament interaction law; periodic images beyond the nearest image are
    not summed, so the box should be interpreted as a local periodic cell.
    """
    if core_radius <= 0.0:
        raise ValueError("core_radius must be positive")
    mids, dls, gammas = _segment_data(filaments, box_length)
    all_points = np.vstack([f.points for f in filaments])
    result = np.zeros_like(all_points)
    prefactor = 1.0 / (4.0 * math.pi)
    for start in range(0, len(all_points), chunk_size):
        stop = min(start + chunk_size, len(all_points))
        r = all_points[start:stop, None, :] - mids[None, :, :]
        r -= box_length * np.round(r / box_length)
        cross = np.cross(dls[None, :, :], r)
        denom = (np.sum(r * r, axis=2) + core_radius ** 2) ** 1.5
        result[start:stop] = prefactor * np.sum(cross * (gammas / denom)[..., None], axis=1)
    out, offset = [], 0
    for f in filaments:
        out.append(result[offset:offset + len(f.points)])
        offset += len(f.points)
    return out


def filament_length(points: np.ndarray, box_length: float = TWO_PI) -> float:
    d = np.roll(points, -1, axis=0) - points
    d -= box_length * np.round(d / box_length)
    return float(np.sum(np.linalg.norm(d, axis=1)))


def curvature(points: np.ndarray, box_length: float = TWO_PI) -> np.ndarray:
    """Discrete curvature magnitude using periodic central differences."""
    prev = np.roll(points, 1, axis=0)
    nxt = np.roll(points, -1, axis=0)
    a = points - prev
    b = nxt - points
    a -= box_length * np.round(a / box_length)
    b -= box_length * np.round(b / box_length)
    ds = 0.5 * (np.linalg.norm(a, axis=1) + np.linalg.norm(b, axis=1))
    tangent_a = a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-15)
    tangent_b = b / np.maximum(np.linalg.norm(b, axis=1, keepdims=True), 1e-15)
    return np.linalg.norm(tangent_b - tangent_a, axis=1) / np.maximum(ds, 1e-15)


def diagnostics(filaments: Sequence[Filament], cfg: NeedleConfig) -> Dict[str, object]:
    vel = induced_velocity(filaments, cfg.core_radius, cfg.box_length)
    per_kind: Dict[str, Dict[str, float]] = {}
    for kind in ("filament", "subvortex", "kelvin"):
        fs = [f for f in filaments if f.kind == kind]
        speeds = [np.linalg.norm(v) for f, v in zip(filaments, vel) if f.kind == kind]
        lengths = [filament_length(f.points, cfg.box_length) for f in fs]
        curvs = [curvature(f.points, cfg.box_length) for f in fs]
        per_kind[kind] = {
            "count": len(fs),
            "circulation_sum": float(sum(f.circulation for f in fs)),
            "total_arclength": float(sum(lengths)),
            "mean_arclength": float(np.mean(lengths)),
            "max_curvature": float(max(float(np.max(c)) for c in curvs)),
            "max_induced_speed": float(max(float(np.max(s)) for s in speeds)),
        }
    return {
        "model": "regularized_biot_savart_vortex_filament",
        "units": "dimensionless",
        "box_length": cfg.box_length,
        "transverse_diameter": cfg.transverse_diameter,
        "needle_length": cfg.needle_length,
        "core_radius": cfg.core_radius,
        "length_to_diameter": cfg.needle_length / cfg.transverse_diameter,
        "filament_count": len(filaments),
        "total_arclength": float(sum(filament_length(f.points, cfg.box_length) for f in filaments)),
        "max_induced_speed": float(max(float(np.max(np.linalg.norm(v, axis=1))) for v in vel)),
        "classes": per_kind,
        "limitations": [
            "not a 3-D Navier-Stokes or atmospheric-FV solution",
            "regularized Biot-Savart law with nearest-image periodic geometry",
            "no reconnection, stretching closure, buoyancy, moisture or radar assimilation",
            "stabilization is a hypothesis; this model does not assume or prove it",
        ],
    }


def diffuse_core(cfg: NeedleConfig, elapsed: float) -> float:
    """Viscous core-radius growth a(t)^2 = a0^2 + 4 nu t."""
    if elapsed < 0.0:
        raise ValueError("elapsed must be non-negative")
    return math.sqrt(cfg.core_radius ** 2 + 4.0 * cfg.viscosity * elapsed)


def evolve_rk2(filaments: Sequence[Filament], cfg: NeedleConfig,
               dt: float) -> List[Filament]:
    """One explicit midpoint (RK2) Lagrangian step.

    Core diffusion is reported separately by ``diffuse_core``; the velocity
    kernel holds the core radius fixed during this short geometric step.
    """
    if dt <= 0.0:
        raise ValueError("dt must be positive")
    v1 = induced_velocity(filaments, cfg.core_radius, cfg.box_length)
    midpoint = [Filament(f.name, f.kind,
                         _wrap(f.points + 0.5 * dt * v, cfg.box_length), f.circulation)
                for f, v in zip(filaments, v1)]
    v2 = induced_velocity(midpoint, cfg.core_radius, cfg.box_length)
    return [Filament(f.name, f.kind,
                     _wrap(f.points + dt * v, cfg.box_length), f.circulation)
            for f, v in zip(filaments, v2)]


def run_scenario(name: str, mix: Dict[str, float], cfg: NeedleConfig = NeedleConfig()) -> Dict[str, object]:
    fs = build_tornado_ensemble(cfg, mix=mix, phase=0.13)
    before = diagnostics(fs, cfg)
    dt = min(1.0e-3, 0.05 * cfg.core_radius / max(float(before["max_induced_speed"]), 1e-12))
    advanced = evolve_rk2(fs, cfg, dt)
    after = diagnostics(advanced, cfg)
    return {
        "scenario": name,
        "mix": dict(mix),
        "dt": dt,
        "before": before,
        "after_one_rk2_step": after,
        "core_radius_after_viscous_diffusion_at_dt": diffuse_core(cfg, dt),
    }
