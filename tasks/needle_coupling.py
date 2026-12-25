"""Divergence-free, grid-filtered coupling of mixed needles to the atmospheric FV branch.

The physical needle dimensions are mapped from the dimensionless needle-model box
onto the atmospheric domain. They are far below the atmospheric mesh spacing.
Consequently this module deposits a Gaussian-filtered vector potential and
explicitly reports the unresolved scale; it is a sensitivity/closure experiment,
not a direct resolution of the proposed structures.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, Tuple
import math
import numpy as np


@dataclass(frozen=True)
class CouplingConfig:
    count_per_class: int = 6
    peak_perturbation_ms: float = 0.25
    filter_sigma_cells: float = 0.5
    seed_radius_fraction: float = 0.035
    mix: Tuple[Tuple[str, float], ...] = (
        ("filament", 1.0), ("subvortex", 1.0), ("kelvin", 1.0)
    )

    def weights(self) -> Dict[str, float]:
        w = dict(self.mix)
        required = ("filament", "subvortex", "kelvin")
        if set(w) != set(required) or any(not np.isfinite(w[k]) or w[k] <= 0 for k in required):
            raise ValueError("mix must contain positive finite weights for all three classes")
        return w


def _curl(A: np.ndarray, spacing: Tuple[float, float, float]) -> np.ndarray:
    """Centered/one-sided tensor-grid curl, using commuting np.gradient operators."""
    dx, dy, dz = spacing
    dAz_dy = np.gradient(A[2], dy, axis=1, edge_order=2)
    dAy_dz = np.gradient(A[1], dz, axis=2, edge_order=2)
    dAx_dz = np.gradient(A[0], dz, axis=2, edge_order=2)
    dAz_dx = np.gradient(A[2], dx, axis=0, edge_order=2)
    dAy_dx = np.gradient(A[1], dx, axis=0, edge_order=2)
    dAx_dy = np.gradient(A[0], dy, axis=1, edge_order=2)
    return np.stack((dAz_dy - dAy_dz, dAx_dz - dAz_dx, dAy_dx - dAx_dy))


def _div(v: np.ndarray, spacing: Tuple[float, float, float]) -> np.ndarray:
    return sum(np.gradient(v[i], spacing[i], axis=i, edge_order=2) for i in range(3))


def _deposit_curve(A: np.ndarray, axes, points: np.ndarray, tangents: np.ndarray,
                   ds: float, sigma: float, weight: float) -> None:
    """Deposit a Gaussian-filtered line-integral contribution to vector potential."""
    x, y, z = axes
    nx, ny, nz = A.shape[1:]
    for p, t in zip(points, tangents):
        ix0 = max(0, int(np.searchsorted(x, p[0] - 3.0*sigma, side="left")))
        ix1 = min(nx, int(np.searchsorted(x, p[0] + 3.0*sigma, side="right")))
        iy0 = max(0, int(np.searchsorted(y, p[1] - 3.0*sigma, side="left")))
        iy1 = min(ny, int(np.searchsorted(y, p[1] + 3.0*sigma, side="right")))
        iz0 = max(0, int(np.searchsorted(z, p[2] - 3.0*sigma, side="left")))
        iz1 = min(nz, int(np.searchsorted(z, p[2] + 3.0*sigma, side="right")))
        if ix0 >= ix1 or iy0 >= iy1 or iz0 >= iz1:
            continue
        xx, yy, zz = np.meshgrid(x[ix0:ix1], y[iy0:iy1], z[iz0:iz1], indexing="ij")
        r2 = (xx-p[0])**2 + (yy-p[1])**2 + (zz-p[2])**2
        kernel = np.exp(-0.5*r2/(sigma*sigma)) * (weight*ds)
        A[:, ix0:ix1, iy0:iy1, iz0:iz1] += t[:, None, None, None] * kernel[None, ...]


def _unit_tangents(points: np.ndarray) -> Tuple[np.ndarray, float]:
    nxt = np.roll(points, -1, axis=0)
    dl = nxt - points
    lengths = np.linalg.norm(dl, axis=1)
    ds = float(np.mean(lengths))
    tangents = dl / np.maximum(lengths[:, None], 1e-30)
    return tangents, ds


def build_divergence_free_perturbation(sim, cfg: CouplingConfig = CouplingConfig()):
    """Return (delta_u, report) for an AtmosphericFiniteVolume-compatible object.

    The returned field is curl(A), so its discrete divergence should be near
    roundoff relative to its gradient scale. The solver state is not modified.
    """
    weights = cfg.weights()
    c = sim.config
    nx, ny, nz = int(c["nx"]), int(c["ny"]), int(c["nz"])
    dx, dy, dz = tuple(float(v) for v in sim.spacing)
    axes = (np.asarray(sim.x), np.asarray(sim.y), np.asarray(sim.z))
    lx, ly, lz = float(c["lx_m"]), float(c["ly_m"]), float(c["lz_m"])
    # The needle-model dimensionless box is 2*pi. Use the smallest domain dimension as
    # the isotropic reference length; do not silently assign SI meaning to pi/1200.
    scale_m_per_unit = min(lx, ly, lz) / (2.0*math.pi)
    diameter_m = (math.pi/1200.0) * scale_m_per_unit
    length_m = (math.pi/30.0) * scale_m_per_unit
    core_m = 0.5 * diameter_m
    sigma = max(core_m, cfg.filter_sigma_cells * min(dx, dy, dz))
    A = np.zeros((3, nx, ny, nz), dtype=np.float64)
    cx, cy = 0.5*(float(axes[0][0])+float(axes[0][-1])), 0.5*(float(axes[1][0])+float(axes[1][-1]))
    radial_offset = cfg.seed_radius_fraction * min(lx, ly)
    zstations = np.linspace(0.12*lz, 0.88*lz, cfg.count_per_class)
    nline, nring, nhelix = 24, 48, max(256, 8*nz)

    # Class 1: short radial filaments, uniformly stationed along the trunk.
    for i, zc in enumerate(zstations):
        theta = 2.0*math.pi*i/cfg.count_per_class
        er = np.array([math.cos(theta), math.sin(theta), 0.0])
        start = np.array([cx, cy, zc]) + radial_offset*er
        pts = start[None, :] + np.linspace(0.0, length_m, nline, endpoint=False)[:, None]*er[None, :]
        tan = np.repeat(er[None, :], nline, axis=0)
        _deposit_curve(A, axes, pts, tan, length_m/nline, sigma, weights["filament"])

    # Class 2: compact horizontal vortex rings, azimuthally staggered.
    ring_r = length_m/(2.0*math.pi)
    for i, zc in enumerate(zstations):
        theta0 = 2.0*math.pi*(i+0.5)/cfg.count_per_class
        rc = radial_offset + 0.5*length_m
        center = np.array([cx + rc*math.cos(theta0), cy + rc*math.sin(theta0), zc])
        th = np.linspace(0.0, 2.0*math.pi, nring, endpoint=False) + 0.17*i
        pts = center[None, :] + np.column_stack((ring_r*np.cos(th), ring_r*np.sin(th), np.zeros(nring)))
        tangents = np.column_stack((-np.sin(th), np.cos(th), np.zeros(nring)))
        _deposit_curve(A, axes, pts, tangents, 2.0*math.pi*ring_r/nring, sigma, weights["subvortex"])

    # Class 3: helical Kelvin-like centreline along the complete vertical trunk.
    z = np.linspace(0.08*lz, 0.92*lz, nhelix, endpoint=False)
    amp = 0.5*diameter_m
    wavelength = max(length_m, 1e-12)
    phase = 2.0*math.pi*z/wavelength
    pts = np.column_stack((cx + amp*np.cos(phase), cy + amp*np.sin(phase), z))
    tangents, ds = _unit_tangents(pts)
    _deposit_curve(A, axes, pts, tangents, ds, sigma, weights["kelvin"])

    delta = _curl(A, (dx, dy, dz))
    raw_peak = float(np.max(np.linalg.norm(delta, axis=0)))
    if not np.isfinite(raw_peak) or raw_peak <= 1e-30:
        raise FloatingPointError("needle vector potential produced a zero or non-finite curl")
    delta *= cfg.peak_perturbation_ms/raw_peak
    div = _div(delta, (dx, dy, dz))
    grad_scale = max(float(np.max(np.abs(delta)))/min(dx,dy,dz), 1e-30)
    div_max = float(np.max(np.abs(div)))
    cell_min = min(dx,dy,dz)
    report = {
        "method": "filtered_vector_potential_curl",
        "all_three_classes_present": True,
        "class_counts": {"filament": cfg.count_per_class, "subvortex": cfg.count_per_class, "kelvin": 1},
        "mix_weights": weights,
        "dimensionless_diameter": math.pi/1200.0,
        "dimensionless_length": math.pi/30.0,
        "length_to_diameter": 40.0,
        "scale_m_per_dimensionless_unit": scale_m_per_unit,
        "nominal_diameter_m": diameter_m,
        "nominal_length_m": length_m,
        "nominal_core_radius_m": core_m,
        "grid_spacing_m": [dx,dy,dz],
        "filter_sigma_m": sigma,
        "cells_across_nominal_diameter": diameter_m/cell_min,
        "nominal_geometry_resolved": bool(diameter_m >= 4.0*cell_min and length_m >= 4.0*cell_min),
        "resolution_warning": "Nominal needle diameter is below the mesh resolution; perturbation is grid-filtered and cannot resolve the proposed geometry.",
        "requested_peak_perturbation_ms": cfg.peak_perturbation_ms,
        "actual_peak_perturbation_ms": float(np.max(np.linalg.norm(delta, axis=0))),
        "divergence_max_s1": div_max,
        "divergence_to_gradient_ratio": div_max/grad_scale,
        "vector_potential_max": float(np.max(np.abs(A))),
    }
    return delta, report


def inject_perturbation(sim, delta_u: np.ndarray) -> Dict[str, float]:
    """Add curl(A) to velocity while preserving density and thermodynamic pressure."""
    rho, u, p, _ = sim.primitive()
    if delta_u.shape != u.shape:
        raise ValueError(f"delta_u shape {delta_u.shape} does not match velocity {u.shape}")
    q_new = sim._conservative(rho, u + delta_u, p)
    # Validate positivity/finiteness before mutating the live solver.
    sim.primitive(q_new)
    before = float(0.5*np.mean(rho*np.sum(u*u, axis=0)))
    after = float(0.5*np.mean(rho*np.sum((u+delta_u)**2, axis=0)))
    sim.q = q_new
    return {"kinetic_energy_density_before_j_m3": before,
            "kinetic_energy_density_after_j_m3": after,
            "kinetic_energy_density_change_j_m3": after-before}
