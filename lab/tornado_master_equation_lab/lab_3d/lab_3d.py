"""Full 3D laboratory of the tornado master equation.

Compares two physical regimes of the interaction between the mirror hyperbolas,
the second (piercing) cylinder and the needles:
  - Mode A (amplification and core widening): weak lateral drift, balanced inflow.
  - Mode B (lateral drift and needle destruction): strong asymmetric wind eroding particles.

Output:
  results/lab_3d_protocol.json
  results/04_mirror_hyperbolas_xy.png
  results/05_full_3d_lab_scene.png
  results/06_lattice_spectrum_and_regimes.png
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]  # package root (master_lab)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.mirror_hyperbolas import HyperbolaConfig, mirror_hyperbola_field_3d
from master_lab.lab_3d import assemble_full_3d_state, run_lattice_stability_stage
from master_lab.needles_twist import nucleation_sites_list, parabolic_needle_tracks

RESULTS_DIR = Path(__file__).resolve().parent / "results"


def plot_mirror_hyperbolas_xy(cfg: ControlVector, hcfg_a: HyperbolaConfig, hcfg_b: HyperbolaConfig, out_path: Path) -> None:
    """(x, y) plot of the mirror hyperbolas: top/bottom flows and input into the piercing cylinder."""
    lim = 260.0
    xs = np.linspace(-lim, lim, 80)
    ys = np.linspace(-lim, lim, 80)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    Z_mid = np.full_like(X, 0.5 * cfg.z_top_m)

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.8), sharey=True)
    fig.patch.set_facecolor("#F7F9FC")

    for ax, hcfg, title in [
        (axes[0], hcfg_a, "Mode A: balanced mirror hyperbolas\n(amplification and needle retention)"),
        (axes[1], hcfg_b, "Mode B: asymmetric lateral drift\n(particle erosion and needle destruction)"),
    ]:
        h = mirror_hyperbola_field_3d(X, Y, Z_mid, hcfg)
        im = ax.contourf(X, Y, h["u_z"], levels=21, cmap="RdBu_r", vmin=-12, vmax=12)
        # Contour lines of the mirror hyperbolas Psi_hyp = const
        ax.contour(X, Y, h["psi_hyp"], levels=12, colors="black", linewidths=0.75, alpha=0.55)
        # Wind-field arrows
        step = 8
        ax.quiver(
            X[::step, ::step], Y[::step, ::step],
            h["u_x"][::step, ::step], h["u_y"][::step, ::step],
            color="#1D3557", alpha=0.75, scale=220, width=0.004,
        )
        # Circles of the piercing cylinder and the tornado core
        circ_p = plt.Circle((0, 0), cfg.R_pierce_m, fill=False, color="#111111", lw=2.2, ls="-", label=r"$R_{\mathrm{pierce}}$")
        circ_c = plt.Circle((0, 0), cfg.r0_m * 2.2, fill=False, color="#FF6B35", lw=1.8, ls="--", label=r"$r_c(z_{\mathrm{mid}})$")
        ax.add_patch(circ_p)
        ax.add_patch(circ_c)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlabel("x (m)")
        ax.set_aspect("equal")
        ax.legend(loc="upper right", fontsize=8, framealpha=0.9)

    axes[0].set_ylabel("y (m)")
    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.82, pad=0.02)
    cbar.set_label(r"$u_z$ phase (m/s): blue -- from the sky, red -- from below", fontsize=9.5)
    fig.suptitle(
        r"Mirror hyperbolas $\Psi_{\mathrm{hyp}} = \Lambda(z)\,xy$ at the input of the second cylinder",
        fontsize=12.5, fontweight="bold", y=0.99,
    )
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_full_3d_lab_scene(cfg: ControlVector, hcfg_a: HyperbolaConfig, out_path: Path) -> None:
    """Full 3D laboratory scene: cone, piercing cylinder, needles and hyperbolas."""
    fig = plt.figure(figsize=(10.0, 7.6))
    fig.patch.set_facecolor("#F7F9FC")
    ax = fig.add_subplot(111, projection="3d")

    theta = np.linspace(0, 2 * math.pi, 44)
    z_surf = np.linspace(0, cfg.z_top_m, 26)
    TH, ZS = np.meshgrid(theta, z_surf)

    # 1. Conical trunk r_c(z)
    alpha_eff = cfg.alpha_c + cfg.cyl_cone_coupling * cfg.u_inflow_ms
    RC = cfg.r0_m + alpha_eff * ZS * (0.35 + 0.65 * np.tanh(ZS / cfg.z_trans_m))
    ax.plot_surface(RC * np.cos(TH), RC * np.sin(TH), ZS, color="#457B9D", alpha=0.14, linewidth=0)

    # 2. Top-to-bottom piercing cylinder R_pierce
    RP = np.full_like(TH, cfg.R_pierce_m)
    ax.plot_surface(RP * np.cos(TH), RP * np.sin(TH), ZS, color="#E63946", alpha=0.16, linewidth=0)

    # 3. Parabolic needles (rivets and screws)
    tracks = parabolic_needle_tracks(cfg)
    for tr in tracks:
        ax.plot(tr["x"], tr["y"], tr["z"], lw=1.8, color="#1D3557", alpha=0.85)

    # 4. Dust/droplet cores (pi/30 and pi/1200)
    sites = nucleation_sites_list(cfg)
    m = sites["is_macro"]
    ax.scatter(sites["x"][m], sites["y"][m], sites["z"][m], c="#F4A261", s=40, label=r"Cores $\pi/30$")
    ax.scatter(sites["x"][~m], sites["y"][~m], sites["z"][~m], c="#2A9D8F", s=28, marker="^", label=r"Cores $\pi/1200$")

    # 5. Mirror hyperbolic lines at three height levels (z=100, 600, 1100 m)
    c_vals = [1800.0, 5200.0]
    for z_lvl, col_sky, col_gnd in [
        (150.0, "#1E88E5", "#E53935"),
        (600.0, "#1565C0", "#C62828"),
        (1050.0, "#0D47A1", "#8E0000"),
    ]:
        xs = np.linspace(20.0, 220.0, 40)
        for C in c_vals:
            ys = C / xs
            mask = ys <= 220.0
            # Pair xy > 0 (flows descending from the sky)
            ax.plot(xs[mask], ys[mask], z_lvl, color=col_sky, lw=1.0, alpha=0.65)
            ax.plot(-xs[mask], -ys[mask], z_lvl, color=col_sky, lw=1.0, alpha=0.65)
            # Mirror pair xy < 0 (flows rising from below)
            ax.plot(xs[mask], -ys[mask], z_lvl, color=col_gnd, lw=1.0, alpha=0.65)
            ax.plot(-xs[mask], ys[mask], z_lvl, color=col_gnd, lw=1.0, alpha=0.65)

    # Legend
    ax.plot([], [], [], color="#1565C0", lw=1.5, label="Hyperbolas: from the sky (xy > 0)")
    ax.plot([], [], [], color="#C62828", lw=1.5, label="Hyperbolas: from below (xy < 0)")
    ax.plot([], [], [], color="#1D3557", lw=1.8, label="Parabolic needles")

    ax.set_title("Full 3D laboratory: cone + piercing cylinder + needles + mirror hyperbolas", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_zlabel("z (m)")
    ax.set_xlim(-240, 240)
    ax.set_ylim(-240, 240)
    ax.set_zlim(0, cfg.z_top_m)
    ax.legend(loc="upper left", fontsize=8)
    ax.view_init(elev=24, azim=36)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_lattice_spectrum_and_survival(state_a: dict, spec_a: dict, state_b: dict, spec_b: dict, out_path: Path) -> None:
    """Spectrum of the lattice matrix operator and the needle-survival profile over height."""
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.8))
    fig.patch.set_facecolor("#F7F9FC")

    # 1. Eigenvalue spectrum of A ∈ R^{3N×3N}
    ax = axes[0]
    ax.scatter(
        spec_a["eigenvalues_real"], spec_a["eigenvalues_imag"],
        s=55, color="#2A9D8F", label=f"Mode A (sigma_max={spec_a['leading_abscissa_s1']:.4f} s^-1)"
    )
    ax.scatter(
        spec_b["eigenvalues_real"], spec_b["eigenvalues_imag"],
        s=55, marker="x", linewidths=2.0, color="#E63946", label=f"Mode B (sigma_max={spec_b['leading_abscissa_s1']:.4f} s^-1)"
    )
    ax.axvline(0.0, color="black", ls="--", lw=1.2)
    ax.set_title("Spectrum of the 3D lattice matrix operator", fontsize=11, fontweight="bold")
    ax.set_xlabel(r"$\mathrm{Re}(\lambda)$ (s$^{-1}$) -- growth/decay rate")
    ax.set_ylabel(r"$\mathrm{Im}(\lambda)$ (s$^{-1}$) -- oscillation frequency")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5)

    # 2. Needle survival profile S_needle(z)
    ax = axes[1]
    zs = state_a["zs"]
    ax.plot(state_a["survival_z"], zs, color="#2A9D8F", lw=2.4, label="Mode A: balanced hyperbolas")
    ax.plot(state_b["survival_z"], zs, color="#E63946", lw=2.4, ls="--", label="Mode B: strong lateral drift")
    ax.axvline(0.55, color="gray", ls=":", lw=1.4, label="Needle erosion threshold (0.55)")
    ax.set_title(r"Needle survival index $S_{\mathrm{needle}}(z)$ against drift", fontsize=11, fontweight="bold")
    ax.set_xlabel(r"$S_{\mathrm{needle}} \in (0, 1]$")
    ax.set_ylabel("Height z (m)")
    ax.set_xlim(0.0, 1.05)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5)

    plt.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True)

    # Mode A: balanced mirror hyperbolas, weak lateral drift
    hcfg_a = HyperbolaConfig(
        strain_rate_s1=0.014,
        angle_deg=15.0,
        crosswind_drift_x_ms=1.5,
        crosswind_drift_y_ms=0.5,
        z_top_m=cfg.z_top_m,
        R_pierce_m=cfg.R_pierce_m,
    )
    # Mode B: strong lateral drift eroding particles and destroying needles
    hcfg_b = HyperbolaConfig(
        strain_rate_s1=0.032,
        angle_deg=45.0,
        crosswind_drift_x_ms=22.0,
        crosswind_drift_y_ms=11.0,
        z_top_m=cfg.z_top_m,
        R_pierce_m=cfg.R_pierce_m,
    )

    print("=== Items 1-4: assembling the 3D states (grid 10x10x8, 2400 degrees of freedom) ===")
    state_a = assemble_full_3d_state(cfg, hcfg_a, nx=10, ny=10, nz=8)
    state_b = assemble_full_3d_state(cfg, hcfg_b, nx=10, ny=10, nz=8)

    print("=== Item 5: assembling the sparse matrix operator and computing its spectrum ===")
    lat_a = run_lattice_stability_stage(state_a, cfg)
    lat_b = run_lattice_stability_stage(state_b, cfg)

    plot_mirror_hyperbolas_xy(cfg, hcfg_a, hcfg_b, RESULTS_DIR / "04_mirror_hyperbolas_xy.png")
    plot_full_3d_lab_scene(cfg, hcfg_a, RESULTS_DIR / "05_full_3d_lab_scene.png")
    plot_lattice_spectrum_and_survival(
        state_a, lat_a["spectrum"], state_b, lat_b["spectrum"],
        RESULTS_DIR / "06_lattice_spectrum_and_regimes.png",
    )

    protocol = {
        "scope_note": (
            "The 3D laboratory implements a genuine sparse matrix operator A ∈ R^{3N×3N} "
            "(scipy.sparse.csr_matrix + eigs) and the exact divergence-free hyperbolic field "
            "Psi_hyp = Lambda(z)*xy. The needle survival thresholds and the coupling to particle "
            "erosion are parameterized research hypotheses."
        ),
        "regime_A_amplification": {
            "summary": state_a["summary"],
            "lattice_spectrum": lat_a["spectrum"],
        },
        "regime_B_lateral_drift_erosion": {
            "summary": state_b["summary"],
            "lattice_spectrum": lat_b["spectrum"],
        },
    }
    (RESULTS_DIR / "lab_3d_protocol.json").write_text(
        json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print(f"Mode A: {state_a['regime_label']} | S_needle={state_a['summary']['mean_needle_survival']:.3f} | sigma_max={lat_a['spectrum']['leading_abscissa_s1']:.5f} s^-1 | nonzeros={lat_a['spectrum']['nonzeros']}")
    print(f"Mode B: {state_b['regime_label']} | S_needle={state_b['summary']['mean_needle_survival']:.3f} | sigma_max={lat_b['spectrum']['leading_abscissa_s1']:.5f} s^-1 | eig_res={lat_b['spectrum']['leading_eig_residual']:.2e}")


if __name__ == "__main__":
    main()
