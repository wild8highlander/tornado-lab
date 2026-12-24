#!/usr/bin/env python3
"""Generate the six figures of the tornado assembly package.

Run: ``python3 research/tornado_assembly/research/make_plots.py``
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    H_TRUNK,
    N_STATIONS,
    N_THETA,
    PHI,
    PLOTS_DIR,
    R_CORE,
    R_FUNNEL,
    RHO_REF,
    V_MAX,
    ensure_dirs,
    meridional_streamfunction,
    meridional_velocity,
    pressure_deficit,
    v_theta,
)

plt.rcParams.update({"figure.dpi": 150, "font.size": 9, "axes.grid": True, "grid.alpha": 0.3})


def load(name: str) -> dict:
    return json.loads((DATA_DIR / f"{name}.json").read_text(encoding="utf-8"))


def plot_phi_funnel() -> None:
    d = load("phi_funnel")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    r = np.linspace(0.0, 3.0 * R_CORE, 600)
    vt = v_theta(r, V_MAX, R_CORE)
    dp = pressure_deficit(r, RHO_REF, V_MAX, R_CORE)
    ax[0].plot(r / R_CORE, vt, color="#1f77b4", lw=2, label=r"$V_\theta$ (m/s)")
    ax[0].axvline(1.0, color="k", ls="--", lw=1)
    ax[0].axvline(PHI, color="#d62728", ls="--", lw=1)
    ax[0].text(1.02, 1.0, "core $R_c$", transform=ax[0].get_xaxis_transform(), fontsize=8)
    ax[0].text(PHI + 0.02, 0.82, r"funnel $R_\varphi$", transform=ax[0].get_xaxis_transform(), fontsize=8)
    ax[0].set_xlabel(r"$r/R_c$")
    ax[0].set_ylabel("tangential velocity (m/s)")
    ax[0].set_title(r"Rankine vortex and $\varphi$-funnel radius")
    ax2 = ax[0].twinx()
    ax2.plot(r / R_CORE, dp, color="#ff7f0e", lw=1.5, ls="-.", label="pressure deficit (Pa)")
    ax2.set_ylabel("pressure deficit (Pa)")
    ax2.grid(False)
    h1, l1 = ax[0].get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax[0].legend(h1 + h2, l1 + l2, loc="center right", fontsize=8)

    rr = np.linspace(0.0, 2.5 * R_FUNNEL, 220)
    zz = np.linspace(0.0, H_TRUNK, 160)
    RR, ZZ = np.meshgrid(rr, zz, indexing="ij")
    psi = meridional_streamfunction(RR, ZZ)
    ax[1].contour(RR / R_CORE, ZZ, psi, levels=24, colors="#2ca02c", linewidths=0.8)
    ax[1].axvline(1.0, color="k", ls="--", lw=1.2)
    ax[1].axvline(PHI, color="#d62728", ls="--", lw=1.2)
    ax[1].axvspan(0.0, 1.0, color="0.85", alpha=0.6)
    ax[1].text(0.5, 0.92 * H_TRUNK, "core\n(no mean\nmeridional flow)", ha="center", fontsize=8)
    ax[1].set_xlim(0, 2.5 * R_FUNNEL / R_CORE)
    ax[1].set_ylim(0, H_TRUNK)
    ax[1].set_xlabel(r"$r/R_c$")
    ax[1].set_ylabel("z (m)")
    ax[1].set_title(r"Annular streamfunction $\psi$ (contours); zero inside core")
    fig.suptitle(r"Block 1: $\varphi$-attractor funnel ($R_\varphi = \varphi R_c$, core area $1/\varphi^2$)", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "01_phi_funnel.png")
    plt.close(fig)


def wall_radius(theta: np.ndarray, z: float, a2: float, a4: float) -> np.ndarray:
    step = 2.0 * math.pi * 458.0 / 1200.0
    dz = H_TRUNK / N_STATIONS
    tw = step * (z / dz - 0.5)
    return R_CORE + a2 * np.cos(2.0 * (theta - tw)) + a4 * np.cos(4.0 * (theta - tw))


def plot_needle_bends() -> None:
    d = load("needle_bends")
    a2 = d["epicyclic_response"]["amplitudes"]["2"]["bend_amplitude_m"]
    a4 = d["epicyclic_response"]["amplitudes"]["4"]["bend_amplitude_m"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    th = np.linspace(0, 2 * math.pi, 500)
    for zf, col in zip((0.0, 0.25, 0.5, 0.75), ("#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd")):
        rw = wall_radius(th, zf * H_TRUNK, a2, a4) / R_CORE
        ax[0].plot(th * 180.0 / math.pi, rw, color=col, lw=1.4, label=f"z = {zf*H_TRUNK:.0f} m")
    ax[0].axhline(1.0, color="k", ls="--", lw=1, label=r"$R_c$")
    ax[0].set_xlabel("azimuth (deg)")
    ax[0].set_ylabel(r"wall radius / $R_c$")
    ax[0].set_xlim(0, 360)
    ax[0].set_title("Bent trunk wall at four stations (30 x 4 needles)")
    ax[0].legend(fontsize=7, ncol=2)

    names = ["m=2", "m=4"]
    bend = [a2, a4]
    eddy = [d["epicyclic_response"]["amplitudes"]["2"]["eddy_swirl_ms"],
            d["epicyclic_response"]["amplitudes"]["4"]["eddy_swirl_ms"]]
    x = np.arange(2)
    ax[1].bar(x - 0.18, bend, width=0.36, color="#1f77b4", label="bend amplitude (m)")
    ax[1].set_ylabel("bend amplitude (m)", color="#1f77b4")
    ax[1].set_xticks(x)
    ax[1].set_xticklabels(names)
    ax[1].set_title(f"Pressure harmonics from four-vortex field (dp_annulus={d['pressure_loading']['pressure_rise_across_annulus_pa']:.1f} Pa)")
    ax12 = ax[1].twinx()
    ax12.bar(x + 0.18, eddy, width=0.36, color="#d62728", label="eddy swirl (m/s)")
    ax12.set_ylabel("eddy swirl (m/s)", color="#d62728")
    ax12.grid(False)
    for i, (b, e) in enumerate(zip(bend, eddy)):
        ax[1].text(i - 0.18, b + 0.1, f"{b:.2f} m", ha="center", fontsize=8)
        ax12.text(i + 0.18, e + 0.2, f"{e:.1f} m/s", ha="center", fontsize=8, color="#d62728")
    h1, l1 = ax[1].get_legend_handles_labels()
    h2, l2 = ax12.get_legend_handles_labels()
    ax[1].legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8)
    fig.suptitle("Block 2: needle bends from funnel pressure harmonics", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "02_needle_bends.png")
    plt.close(fig)


def plot_b_water() -> None:
    d = load("b_water")
    nodes = d["nodes"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    sb = np.linspace(0.60, 0.95, 300)
    chi = sb * np.sqrt(1.0 - sb ** 2)
    ax[0].plot(sb, chi, color="k", lw=1.5, label=r"$\chi = \sin\beta\cos\beta$")
    labels = [
        ("baseline", "baseline", "#1f77b4", "o"),
        ("additive_minus_b", r"additive $-b$", "#2ca02c", "s"),
        ("multiplicative_1_minus_b", r"multiplicative $(1-b)$", "#d62728", "^"),
        ("exact_beta_45_mult", r"exact $45^\circ$", "#9467bd", "D"),
    ]
    for key, lab, col, marker in labels:
        n = nodes[key]
        ax[0].scatter([n["sin_beta"]], [n["chi"]], color=col, marker=marker, s=45, zorder=5, label=lab)
    ax[0].axhline(0.5, color="0.5", ls=":", lw=1)
    ax[0].set_xlabel(r"$\sin\beta$")
    ax[0].set_ylabel(r"chirality $\chi$")
    ax[0].set_title("Screw chirality and b-corrected nodes")
    ax[0].legend(fontsize=7, loc="lower left")
    ax[0].text(0.61, 0.502, r"$\chi_{max}=0.5$", fontsize=8, color="0.4")

    part = d["water_partition"]
    keys = ["baseline", "additive_minus_b", "multiplicative_1_minus_b"]
    labs = ["baseline", "additive -b", "mult. (1-b)"]
    fz = [part[k]["vertical_redirect_fraction"] for k in keys]
    fl = [part[k]["lateral_trunk_fraction"] for k in keys]
    x = np.arange(len(keys))
    ax[1].bar(x, fz, color="#2ca02c", label="redirected upward $f_z$")
    ax[1].bar(x, fl, bottom=fz, color="#1f77b4", label="lateral trunk load $f_{lat}$")
    for i, (a, b) in enumerate(zip(fz, fl)):
        ax[1].text(i, a / 2.0, f"{a:.3f}", ha="center", color="white", fontsize=8)
        ax[1].text(i, a + b / 2.0, f"{b:.3f}", ha="center", color="white", fontsize=8)
    ax[1].set_xticks(x)
    ax[1].set_xticklabels(labs)
    ax[1].set_ylim(0, 1.0)
    ax[1].set_ylabel("share of captured water flux")
    ax[1].set_title("Water flux partition (declared condensate closure)")
    ax[1].legend(fontsize=8, loc="lower right")
    fig.suptitle("Block 3: b-correction concentrates and redirects captured water", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "03_b_water.png")
    plt.close(fig)


def plot_trajectories() -> None:
    d = load("screws_debris")
    rows = list(csv.DictReader((DATA_DIR / "particle_trajectories.csv").open(encoding="utf-8")))
    colors = {"dust": "#1f77b4", "sand": "#ff7f0e", "soil_clod": "#8c564b", "leaf_debris": "#2ca02c"}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for name, col in colors.items():
        pts = [r for r in rows if r["class"] == name]
        x = np.array([float(r["x_m"]) for r in pts])
        y = np.array([float(r["y_m"]) for r in pts])
        z = np.array([float(r["z_m"]) for r in pts])
        ax[0].plot(x, y, color=col, lw=1.4, label=name)
        ax[0].scatter(x[0], y[0], color=col, s=18)
        ds = np.sqrt(np.diff(x) ** 2 + np.diff(y) ** 2)
        s = np.concatenate([[0.0], np.cumsum(ds)])
        ax[1].plot(s, z, color=col, lw=1.4, label=name)
        if len(s) >= 4:
            coef = np.polyfit(s, z, 2)
            ss = np.linspace(s.min(), s.max(), 200)
            ax[1].plot(ss, np.polyval(coef, ss), color=col, ls="--", lw=0.8, alpha=0.7)
    th = np.linspace(0, 2 * math.pi, 400)
    ax[0].plot(R_CORE * np.cos(th), R_CORE * np.sin(th), "k--", lw=1, label=r"$R_c$")
    ax[0].plot(R_FUNNEL * np.cos(th), R_FUNNEL * np.sin(th), "r--", lw=1, label=r"$R_\varphi$")
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("x (m)")
    ax[0].set_ylabel("y (m)")
    ax[0].set_title("Top view: debris rises around the bent trunk")
    ax[0].legend(fontsize=7, loc="upper right")
    ax[0].set_xlim(0, 1.7 * R_FUNNEL)
    ax[0].set_ylim(-0.2 * R_FUNNEL, 0.9 * R_FUNNEL)
    ax[1].axhline(H_TRUNK, color="k", ls=":", lw=1)
    ax[1].text(0.01, H_TRUNK + 2, "trunk top", fontsize=7)
    ax[1].set_xlabel("horizontal path length s (m)")
    ax[1].set_ylabel("z (m)")
    ax[1].set_title("Side view z(s): dashed = local quadratic fit")
    ax[1].legend(fontsize=7, loc="lower right")
    fig.suptitle("Block 4: screws and debris lifted along the trunk", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "04_screws_trajectories.png")
    plt.close(fig)


def plot_rivets() -> None:
    d = load("rivets_heating")
    sweep = d["sweep"]
    u = np.array([r["u_head_ms"] for r in sweep])
    dT = np.array([r["temperature_rise_k"] for r in sweep])
    dp = np.array([r["stagnation_pressure_pa"] for r in sweep])
    dw = np.array([r["buoyant_updraft_over_trunk_ms"] for r in sweep])
    cases = d["committed_headwind_cases"]
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.9))
    ax[0].plot(u, dT, color="#d62728", lw=1.8)
    ax[0].set_xlabel("headwind $U_{head}$ (m/s)")
    ax[0].set_ylabel("friction temperature rise (K)")
    ax[0].set_title(r"$\Delta T = r U_{rel}^2/(2c_p)$")
    ax[1].plot(u, dp / 1000.0, color="#1f77b4", lw=1.8)
    ax[1].set_xlabel("headwind $U_{head}$ (m/s)")
    ax[1].set_ylabel("stagnation pressure (kPa)")
    ax[1].set_title(r"$\Delta p_{stag} = \frac{1}{2}\rho U_{rel}^2$")
    ax[2].plot(u, dw, color="#2ca02c", lw=1.8)
    ax[2].set_xlabel("headwind $U_{head}$ (m/s)")
    ax[2].set_ylabel("buoyant updraft over trunk (m/s)")
    ax[2].set_title(r"$\Delta w \approx \sqrt{2 a_b H}$")
    for a in ax:
        for c in cases.values():
            a.axvline(c["u_head_ms"], color="0.5", ls=":", lw=0.8)
    # annotate the 18Z bulk-shear case once
    c18 = cases["sounding_bulk_shear_18z"]
    ax[0].scatter([c18["u_head_ms"]], [c18["temperature_rise_k"]], color="k", s=25, zorder=5)
    ax[0].text(c18["u_head_ms"] + 1.0, c18["temperature_rise_k"], f"{c18['temperature_rise_k']:.2f} K", fontsize=7)
    ax[1].scatter([c18["u_head_ms"]], [c18["stagnation_pressure_pa"] / 1000.0], color="k", s=25, zorder=5)
    ax[1].text(c18["u_head_ms"] + 1.0, c18["stagnation_pressure_pa"] / 1000.0, f"{c18['stagnation_pressure_pa']/1000:.2f} kPa", fontsize=7)
    ax[2].scatter([c18["u_head_ms"]], [c18["buoyant_updraft_over_trunk_ms"]], color="k", s=25, zorder=5)
    ax[2].text(c18["u_head_ms"] + 1.0, c18["buoyant_updraft_over_trunk_ms"], f"{c18['buoyant_updraft_over_trunk_ms']:.2f} m/s", fontsize=7)
    fig.suptitle(r"Block 5: rivet friction heating, $U_{rel} = U_{head} + V_{max}$ (vertical lines = committed headwind scales)", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "05_rivets_heating.png")
    plt.close(fig)


def plot_comparison() -> None:
    res = load("assembly_results")
    emp = load("empirical_reference")
    riv = load("rivets_heating")
    ind = emp["indicators"]
    cases = riv["committed_headwind_cases"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))

    wind_labels = ["model V_max", "model inflow", "radar radial\npeak |v|", "18Z bulk\nshear", "surface\nstorm-rel."]
    wind_vals = [V_MAX, 20.0, ind["ktlx_radial_abs_max_ms"], ind["bulk_shear_18z_ms"],
                 cases["surface_storm_relative_12z"]["u_head_ms"]]
    cols = ["#1f77b4", "#1f77b4", "#d62728", "#ff7f0e", "#2ca02c"]
    bars = ax[0].bar(wind_labels, wind_vals, color=cols)
    for b, v in zip(bars, wind_vals):
        ax[0].text(b.get_x() + b.get_width() / 2, v + 0.5, f"{v:.1f}", ha="center", fontsize=8)
    ax[0].set_ylabel("m/s")
    ax[0].set_title("Wind-speed context (different observables)")
    ax[0].tick_params(axis="x", labelsize=7)

    temp_labels = ["friction\nsurface", "friction\n12Z shear", "friction\n18Z shear", "radar\nheadwind",
                   "CAPE/cp\n12Z", "CAPE/cp\n18Z"]
    temp_vals = [
        cases["surface_storm_relative_12z"]["temperature_rise_k"],
        cases["sounding_bulk_shear_12z"]["temperature_rise_k"],
        cases["sounding_bulk_shear_18z"]["temperature_rise_k"],
        cases["radar_folded_radial_peak"]["temperature_rise_k"],
        riv["cape_context"]["CAPE_over_cp_12z_k"],
        riv["cape_context"]["CAPE_over_cp_18z_k"],
    ]
    tcols = ["#1f77b4"] * 4 + ["#9467bd"] * 2
    bars = ax[1].bar(temp_labels, temp_vals, color=tcols)
    for b, v in zip(bars, temp_vals):
        ax[1].text(b.get_x() + b.get_width() / 2, v + 0.06, f"{v:.2f}", ha="center", fontsize=7)
    ax[1].set_ylabel("temperature scale (K)")
    ax[1].set_title("Friction heating vs CAPE/cp (context only)")
    ax[1].tick_params(axis="x", labelsize=7)
    fig.suptitle(f"Block 6: model vs committed empirical sample — {res['comparison']['comparable_true']} of "
                 f"{res['comparison']['rows']} pairs marked like-for-like", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "06_empirical_comparison.png")
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    plot_phi_funnel()
    plot_needle_bends()
    plot_b_water()
    plot_trajectories()
    plot_rivets()
    plot_comparison()
    print("make_plots: wrote", ", ".join(sorted(p.name for p in PLOTS_DIR.glob("*.png"))))


if __name__ == "__main__":
    main()
