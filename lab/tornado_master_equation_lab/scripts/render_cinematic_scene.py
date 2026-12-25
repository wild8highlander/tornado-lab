"""Кинематографическая 3D-сцена движения: Мастер-модель v5 vs Эмпирический эталон (MP4 + постер)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, FFMpegWriter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.needles_twist import parabolic_needle_tracks

RESULTS_DIR = ROOT / "results"


def build_cinematic_scene(out_mp4: Path, out_poster: Path, n_frames: int = 48, fps: int = 12) -> None:
    cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True)
    tracks = parabolic_needle_tracks(cfg, n_points=55)

    # Поверхности конуса и пронзающего цилиндра
    theta = np.linspace(0, 2 * math.pi, 32)
    z_surf = np.linspace(0, cfg.z_top_m, 20)
    TH, ZS = np.meshgrid(theta, z_surf)

    alpha_eff = cfg.alpha_c + cfg.cyl_cone_coupling * cfg.u_inflow_ms
    RC_model = cfg.r0_m * (1.0 - 0.28 * np.exp(-ZS / 220.0)) + alpha_eff * ZS * (0.35 + 0.65 * np.tanh(ZS / cfg.z_trans_m))
    # Эмпирический эталон: более узкий тонкий приземный слой (~20 м) и плавный двухъячейковый конус
    RC_emp = 55.0 + 0.11 * ZS * (0.15 + 0.85 * np.tanh(ZS / 35.0))
    RP = np.full_like(TH, cfg.R_pierce_m)

    # Статичные зеркальные гиперболы на средней высоте
    xs_h = np.linspace(22.0, 195.0, 30)
    ys_h = 3200.0 / xs_h
    mask_h = ys_h <= 195.0

    # Случайное облако частиц пыли/обломков вокруг воронки (WEH-кольцо)
    rng = np.random.default_rng(2026)
    n_pts = 140
    pz0 = rng.uniform(0.0, cfg.z_top_m, size=n_pts)
    pr_m = (cfg.r0_m + 0.12 * pz0) * rng.uniform(1.05, 1.85, size=n_pts)
    pr_e = (55.0 + 0.11 * pz0) * rng.uniform(1.0, 1.7, size=n_pts)
    paz0 = rng.uniform(0.0, 2 * math.pi, size=n_pts)

    fig = plt.figure(figsize=(13.6, 6.8), facecolor="#0B1320")
    ax_l = fig.add_subplot(121, projection="3d", facecolor="#0B1320")
    ax_r = fig.add_subplot(122, projection="3d", facecolor="#0B1320")
    hud_text = fig.text(
        0.5, 0.03, "", ha="center", va="bottom", color="#E0E7FF", fontsize=10,
        family="monospace",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#162235", edgecolor="#38BDF8", lw=1.2),
    )

    def style_ax(ax, title: str, color_title: str):
        ax.set_facecolor("#0B1320")
        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False
        ax.xaxis.pane.set_edgecolor("#22344D")
        ax.yaxis.pane.set_edgecolor("#22344D")
        ax.zaxis.pane.set_edgecolor("#22344D")
        ax.tick_params(colors="#94A3B8", labelsize=7.5)
        ax.set_xlim(-220, 220)
        ax.set_ylim(-220, 220)
        ax.set_zlim(0, cfg.z_top_m)
        ax.set_xlabel("x (м)", color="#94A3B8", fontsize=8)
        ax.set_ylabel("y (м)", color="#94A3B8", fontsize=8)
        ax.set_zlabel("z (м)", color="#94A3B8", fontsize=8)
        ax.set_title(title, color=color_title, fontsize=11.5, fontweight="bold", pad=8)

    def update(frame: int):
        t = frame / max(n_frames - 1, 1)
        drift_x = -45.0 + 90.0 * t
        drift_y = 18.0 * math.sin(2.0 * math.pi * t)
        spin = 2.0 * math.pi * 1.5 * t
        azim = 28.0 + 36.0 * t

        ax_l.cla()
        ax_r.cla()
        style_ax(ax_l, "Мастер-модель v5 (конус + иглы + S_pierce + ЭМ)", "#38BDF8")
        style_ax(ax_r, "Эмпирический эталон (двухъячейковый + WEH)", "#F59E0B")

        # --- Левая сцена: наша модель ---
        ax_l.plot_surface(drift_x + RC_model * np.cos(TH), drift_y + RC_model * np.sin(TH), ZS, color="#38BDF8", alpha=0.16, linewidth=0)
        ax_l.plot_surface(drift_x + RP * np.cos(TH), drift_y + RP * np.sin(TH), ZS, color="#EF4444", alpha=0.20, linewidth=0)

        # Вращающиеся параболические иглы-заклёпки
        for tr in tracks:
            xr = tr["r"] * np.cos(tr["azimuth"] + spin)
            yr = tr["r"] * np.sin(tr["azimuth"] + spin)
            ax_l.plot(drift_x + xr, drift_y + yr, tr["z"], color="#FDE047", lw=1.6, alpha=0.88)

        # Поднимающееся пылевое облако
        pz_cur = (pz0 + 320.0 * t) % cfg.z_top_m
        paz_cur = paz0 + spin * (1.2 - 0.4 * pz_cur / cfg.z_top_m)
        ax_l.scatter(
            drift_x + pr_m * np.cos(paz_cur), drift_y + pr_m * np.sin(paz_cur), pz_cur,
            c="#FB923C", s=8, alpha=0.72,
        )

        # Зеркальные гиперболы (600 м)
        ax_l.plot(drift_x + xs_h[mask_h], drift_y + ys_h[mask_h], 600.0, color="#60A5FA", lw=1.2, alpha=0.7)
        ax_l.plot(drift_x - xs_h[mask_h], drift_y - ys_h[mask_h], 600.0, color="#60A5FA", lw=1.2, alpha=0.7)
        ax_l.plot(drift_x + xs_h[mask_h], drift_y - ys_h[mask_h], 600.0, color="#F87171", lw=1.2, alpha=0.7)
        ax_l.plot(drift_x - xs_h[mask_h], drift_y + ys_h[mask_h], 600.0, color="#F87171", lw=1.2, alpha=0.7)

        # --- Правая сцена: эмпирический эталон ---
        ax_r.plot_surface(drift_x + RC_emp * np.cos(TH), drift_y + RC_emp * np.sin(TH), ZS, color="#F59E0B", alpha=0.16, linewidth=0)
        ax_r.plot_surface(drift_x + 38.0 * np.cos(TH), drift_y + 38.0 * np.sin(TH), ZS, color="#60A5FA", alpha=0.18, linewidth=0)
        ax_r.scatter(
            drift_x + pr_e * np.cos(paz_cur * 0.9), drift_y + pr_e * np.sin(paz_cur * 0.9), pz_cur,
            c="#E2E8F0", s=8, alpha=0.68,
        )
        # Приземное кольцо тонкого притока (15 м)
        ring_x = drift_x + 150.0 * np.cos(theta + spin * 0.3)
        ring_y = drift_y + 150.0 * np.sin(theta + spin * 0.3)
        ax_r.plot(ring_x, ring_y, np.full_like(theta, 15.0), color="#34D399", lw=2.0, alpha=0.9)

        ax_l.view_init(elev=20, azim=azim)
        ax_r.view_init(elev=20, azim=azim)

        hud_text.set_text(
            f"t = {t*12.0:4.1f} s  |  r_c(0): 25.2 м (v5) vs 55.0 м (эт.)  |  "
            f"Снос x: {drift_x:+5.1f} м  |  Ньютон 1,3: 0.0e+00  |  WEH: 0.003  |  Сходство: 83.3%"
        )
        fig.suptitle(
            "Кинематографическая 3D-сцена движения торнадо: Мастер-формула v5 vs Эмпирический эталон",
            color="#F8FAFC", fontsize=13.5, fontweight="bold", y=0.96,
        )

    anim = FuncAnimation(fig, update, frames=n_frames, interval=1000 // fps)
    writer = FFMpegWriter(fps=fps, bitrate=1800, codec="libx264")
    anim.save(str(out_mp4), writer=writer)

    # Сохраняем ключевой постер (середина анимации)
    update(n_frames // 2)
    fig.savefig(out_poster, dpi=140, facecolor="#0B1320", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    build_cinematic_scene(
        RESULTS_DIR / "09_cinematic_comparison.mp4",
        RESULTS_DIR / "09_cinematic_poster.png",
        n_frames=48,
        fps=12,
    )
    print("Cinematic MP4 & poster created.")


if __name__ == "__main__":
    main()
