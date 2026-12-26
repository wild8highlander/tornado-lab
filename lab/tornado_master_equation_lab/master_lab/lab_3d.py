"""Full 3D laboratory of the tornado master equation.

Combines, in a single 3D space (x, y, z):
  1. The conical trunk r_c(z) + lateral cylinder S_cyl
  2. The top-to-bottom piercing cylinder S_pierce (counter-directed phase flows)
  3. The mirror hyperbolas Psi_hyp(x, y, z) (flows from the sky above and from below)
  4. The needle "rivets" (pi/30 and pi/1200) + their survival index against lateral drift
  5. The superimposed lattice matrix operator A ∈ R^{3N×3N} and the stability spectrum
"""

from __future__ import annotations

import numpy as np
from .config import ControlVector
from .cone_profile import conical_tornado_state
from .lateral_cylinder import lateral_cylinder_velocity
from .piercing_cylinder import piercing_cylinder_field
from .mirror_hyperbolas import (
    HyperbolaConfig,
    mirror_hyperbola_field_3d,
    needle_survival_index,
)
from .lattice_operator_3d import build_lattice_operator_3d, compute_lattice_spectrum


def assemble_full_3d_state(
    cfg: ControlVector,
    hcfg: HyperbolaConfig,
    nx: int = 10,
    ny: int = 10,
    nz: int = 8,
    *, axes: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> dict:
    """Assembles the full 3D field (u_x, u_y, u_z) and all operator layers."""
    lim = cfg.domain_radius_m
    xs = np.linspace(-lim, lim, nx)
    ys = np.linspace(-lim, lim, ny)
    zs = np.linspace(0.0, cfg.z_top_m, nz)
    if axes is not None:
        xs, ys, zs = axes
        if tuple(map(len, axes)) != (nx, ny, nz):
            raise ValueError('axes must match grid dimensions')
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    R = np.sqrt(X**2 + Y**2)
    r_safe = np.maximum(R, 1e-6)
    cos_t = X / r_safe
    sin_t = Y / r_safe

    # 1: conical trunk
    cone = conical_tornado_state(R, Z, cfg)
    # 1b: lateral cylinder S_cyl
    cyl = lateral_cylinder_velocity(R, Z, cfg)
    # 2: piercing cylinder S_pierce
    pierce = piercing_cylinder_field(R, Z, cfg)

    ur = cone["u_r"] + cyl["u_r_cyl"] + pierce["u_r_pierce"]
    ut = cone["u_theta"] + cyl["u_theta_cyl"] + pierce["u_theta_pierce"]
    uz = cone["u_z"] + cyl["u_z_cyl"] + pierce["u_z_pierce"]

    # Conversion to the Cartesian 3D grid
    ux_base = ur * cos_t - ut * sin_t
    uy_base = ur * sin_t + ut * cos_t
    uz_base = uz

    # 3: mirror hyperbolas (wind flows from the sky and from below)
    hyp = mirror_hyperbola_field_3d(X, Y, Z, hcfg)

    ux_tot = ux_base + hyp["u_x"]
    uy_tot = uy_base + hyp["u_y"]
    uz_tot = uz_base + hyp["u_z"]

    # 4: needle survival over height (resistance to lateral drift vs erosion)
    drift_xy_z = np.sqrt(np.mean(hyp["u_x"] ** 2 + hyp["u_y"] ** 2, axis=(0, 1)))
    core_swirl_z = np.max(np.abs(cone["u_theta"]), axis=(0, 1))
    shear_ratio_z = drift_xy_z / np.maximum(core_swirl_z, 1.0)
    survival_z = needle_survival_index(
        drift_xy_z,
        anchoring_speed_ms=max(0.5 * cfg.u_max_ref, 5.0),
        shear_ratio=shear_ratio_z,
    )
    survival_3d = np.broadcast_to(survival_z[None, None, :], ux_tot.shape).copy()

    # Effective damping of perturbations by the needles (as the needles erode, damping drops)
    needle_damp_3d = 0.008 * survival_3d

    # Regime classification
    mean_survival = float(np.mean(survival_z))
    if mean_survival >= 0.72 and hyp["mean_inflow_into_pierce_ms"] >= 0.0:
        regime_label = "amplification_and_core_widening"
    elif mean_survival < 0.55:
        regime_label = "lateral_drift_and_needle_erosion"
    else:
        regime_label = "transitional_balance"

    return {
        "xs": xs,
        "ys": ys,
        "zs": zs,
        "X": X,
        "Y": Y,
        "Z": Z,
        "R": R,
        "ux_total": ux_tot,
        "uy_total": uy_tot,
        "uz_total": uz_tot,
        "hyp": hyp,
        "cone": cone,
        "cyl": cyl,
        "pierce": pierce,
        "survival_z": survival_z,
        "survival_3d": survival_3d,
        "needle_damp_3d": needle_damp_3d,
        "regime_label": regime_label,
        "summary": {
            "regime_label": regime_label,
            "mean_needle_survival": mean_survival,
            "min_needle_survival": float(np.min(survival_z)),
            "inflow_into_pierce_ms": hyp["mean_inflow_into_pierce_ms"],
            "crosswind_drift_mag_ms": hyp["crosswind_drift_mag_ms"],
            "max_shear_at_pierce_ms": hyp["max_shear_at_pierce_ms"],
            "max_total_speed_ms": float(np.max(np.sqrt(ux_tot**2 + uy_tot**2 + uz_tot**2))),
            "counterflow_volume_fraction": float(np.mean(uz_tot < 0.0)),
        },
    }


def run_lattice_stability_stage(state_3d: dict, cfg: ControlVector) -> dict:
    """Assembles the sparse 3D-lattice matrix and computes its spectrum."""
    A = build_lattice_operator_3d(
        ux0=state_3d["ux_total"],
        uy0=state_3d["uy_total"],
        uz0=state_3d["uz_total"],
        xs=state_3d["xs"],
        ys=state_3d["ys"],
        zs=state_3d["zs"],
        nu_eff=18.0,  # turbulent LES viscosity (m^2/s) on the coarse 3D lattice
        coriolis_f=cfg.coriolis_f,
        needle_damping_s1=state_3d["needle_damp_3d"],
    )
    spec = compute_lattice_spectrum(A, k_eigs=8)
    return {"matrix": A, "spectrum": spec}
