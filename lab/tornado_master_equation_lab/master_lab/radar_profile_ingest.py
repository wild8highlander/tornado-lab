"""Загрузка и сопряжение радиально-высотных профилей доплеровского радара (DOW/RaXPol) с v6/v7.

Честное разграничение:
- Функция load_radar_profile_csv() принимает ЛЮБОЙ реальный CSV-профиль
  с колонками: z_m, r_m, u_theta_ms (опционально u_r_ms, u_z_ms).
- Встроенный генератор generate_literature_envelope_csv() создаёт явно помеченные
  синтетические эталонные CSV по опубликованным характерным диапазонам
  (Spencer-класс и El-Reno-класс), НЕ выдавая их за сырые бинарные сканы DOW/RaXPol.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
from scipy.optimize import least_squares

from .config import ControlVector
from .cone_profile import conical_tornado_state
from .stretched_lattice_v6 import build_stretched_z_grid, build_coupled_6n_nonuniform
from .newton_balance import compute_coupled_spectrum, audit_newton_third_law


REQUIRED_COLS = ("z_m", "r_m", "u_theta_ms")


def load_radar_profile_csv(csv_path: str | Path) -> dict:
    """Читает радиально-высотный CSV-профиль доплеровского радара."""
    path = Path(csv_path)
    z_list, r_list, ut_list, ur_list, uz_list = [], [], [], [], []
    with path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError(f"Пустой CSV-файл: {path}")
        for col in REQUIRED_COLS:
            if col not in reader.fieldnames:
                raise ValueError(f"В {path} отсутствует обязательная колонка: {col}")
        has_ur = "u_r_ms" in reader.fieldnames
        has_uz = "u_z_ms" in reader.fieldnames
        for row in reader:
            z_list.append(float(row["z_m"]))
            r_list.append(float(row["r_m"]))
            ut_list.append(float(row["u_theta_ms"]))
            ur_list.append(float(row["u_r_ms"]) if has_ur else 0.0)
            uz_list.append(float(row["u_z_ms"]) if has_uz else 0.0)

    return {
        "source_file": str(path.name),
        "z_m": np.asarray(z_list, dtype=float),
        "r_m": np.asarray(r_list, dtype=float),
        "u_theta_ms": np.asarray(ut_list, dtype=float),
        "u_r_ms": np.asarray(ur_list, dtype=float),
        "u_z_ms": np.asarray(uz_list, dtype=float),
    }


def generate_literature_envelope_csv(
    out_path: str | Path,
    r0_m: float,
    alpha_c: float,
    u_max_ms: float,
    w_up_ms: float,
    w_down_ms: float,
    r_pierce_m: float,
    z_trans_m: float = 20.0,
    z_top_m: float = 1200.0,
    nr: int = 24,
    nz: int = 16,
    noise_ms: float = 0.8,
    seed: int = 7,
) -> Path:
    """Создаёт явно помеченный синтетический контрольный CSV по опубликованным диапазонам."""
    rng = np.random.default_rng(seed)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    r_1d = np.linspace(0.0, 350.0, nr)
    z_1d = build_stretched_z_grid(z_top_m, nz, stretch_power=2.2)

    with out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["z_m", "r_m", "u_theta_ms", "u_r_ms", "u_z_ms"])
        for z in z_1d:
            rc = r0_m + alpha_c * z * (0.35 + 0.65 * math.tanh(z / max(z_trans_m, 1.0)))
            um = u_max_ms * (r0_m / rc)
            for r in r_1d:
                eta = r / max(rc, 1e-6)
                ut = um * eta * math.exp(-0.5 * (eta**2 - 1.0)) + rng.normal(0.0, noise_ms)
                ur = -0.25 * um * math.exp(-0.5 * (eta - 1.0) ** 2) * math.exp(-z / 180.0)
                uz = w_up_ms * math.exp(-(eta**2)) + w_down_ms * math.exp(-((r / max(r_pierce_m, 1e-6)) ** 2)) * math.tanh(z / 80.0)
                writer.writerow([f"{z:.3f}", f"{r:.3f}", f"{max(ut, 0.0):.4f}", f"{ur:.4f}", f"{uz:.4f}"])
    return out


def fit_master_cone_to_radar(data: dict, z_trans_m: float = 20.0) -> dict:
    """Подгоняет (r0_m, u_max_ref, alpha_c) мастер-модели к загруженному радарному CSV."""
    r = data["r_m"]
    z = data["z_m"]
    ut_obs = data["u_theta_ms"]

    def residuals(params: np.ndarray) -> np.ndarray:
        r0, umax, alpha = params
        rc = r0 + alpha * z * (0.35 + 0.65 * np.tanh(z / max(z_trans_m, 1.0)))
        um = umax * (r0 / np.maximum(rc, 1e-6))
        eta = r / np.maximum(rc, 1e-6)
        ut_mod = um * eta * np.exp(-0.5 * (eta**2 - 1.0))
        return ut_mod - ut_obs

    x0 = np.array([max(float(np.median(r[ut_obs >= 0.85 * np.max(ut_obs)])), 20.0), float(np.max(ut_obs)), 0.08])
    bounds = ([10.0, 5.0, 0.0], [220.0, 130.0, 0.35])
    opt = least_squares(residuals, x0, bounds=bounds)
    r0_fit, umax_fit, alpha_fit = [float(v) for v in opt.x]
    res = residuals(opt.x)
    rmse = float(np.sqrt(np.mean(res**2)))
    mae = float(np.mean(np.abs(res)))
    ss_tot = float(np.sum((ut_obs - np.mean(ut_obs)) ** 2)) + 1e-12
    r2 = float(1.0 - np.sum(res**2) / ss_tot)

    return {
        "r0_m": r0_fit,
        "u_max_ref_ms": umax_fit,
        "alpha_c": alpha_fit,
        "rmse_ms": rmse,
        "mae_ms": mae,
        "r2": r2,
    }


def evaluate_abscissa_radar_vs_model(
    data: dict,
    fit: dict,
    nx: int = 8,
    ny: int = 8,
    nz: int = 9,
    z_trans_m: float = 20.0,
) -> dict:
    """Сравнивает абсциссу роста σ_max 6N-матрицы на интерполированном радарном поле и на модели."""
    z_top = float(np.max(data["z_m"]))
    r_max = float(np.max(data["r_m"]))
    xs = np.linspace(-r_max, r_max, nx)
    ys = np.linspace(-r_max, r_max, ny)
    zs = build_stretched_z_grid(z_top, nz, stretch_power=2.6)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    R = np.sqrt(X**2 + Y**2)
    r_safe = np.maximum(R, 1e-6)

    # Интерполяция (r, z) -> 3D (x, y, z) для радарных данных
    pts = np.column_stack([data["r_m"], data["z_m"]])
    target = np.column_stack([R.ravel(), Z.ravel()])

    def interp_field(vals: np.ndarray) -> np.ndarray:
        lin = LinearNDInterpolator(pts, vals)(target)
        nan_mask = np.isnan(lin)
        if np.any(nan_mask):
            lin[nan_mask] = NearestNDInterpolator(pts, vals)(target[nan_mask])
        return lin.reshape(R.shape)

    ut_rad = interp_field(data["u_theta_ms"])
    ur_rad = interp_field(data["u_r_ms"])
    uz_rad = interp_field(data["u_z_ms"])
    ux_rad = ur_rad * (X / r_safe) - ut_rad * (Y / r_safe)
    uy_rad = ur_rad * (Y / r_safe) + ut_rad * (X / r_safe)

    cfg_fit = ControlVector(
        cone_mode="smooth_tanh",
        r0_m=fit["r0_m"],
        u_max_ref=fit["u_max_ref_ms"],
        alpha_c=fit["alpha_c"],
        cyl_enabled=False,  # уже поглощено в подогнанном alpha_c
        pierce_enabled=True,
        z_trans_m=z_trans_m,
        z_top_m=z_top,
        domain_radius_m=r_max,
    )
    cone_mod = conical_tornado_state(R, Z, cfg_fit)
    ux_mod = cone_mod["u_r"] * (X / r_safe) - cone_mod["u_theta"] * (Y / r_safe)
    uy_mod = cone_mod["u_r"] * (Y / r_safe) + cone_mod["u_theta"] * (X / r_safe)
    uz_mod = cone_mod["u_z"]

    surv_ones = np.ones_like(ux_mod)
    c_rad = build_coupled_6n_nonuniform(ux_rad, uy_rad, uz_rad, surv_ones, xs, ys, zs, cfg_fit)
    c_mod = build_coupled_6n_nonuniform(ux_mod, uy_mod, uz_mod, surv_ones, xs, ys, zs, cfg_fit)

    spec_rad = compute_coupled_spectrum(c_rad["M_6n"], k_eigs=8)
    spec_mod = compute_coupled_spectrum(c_mod["M_6n"], k_eigs=8)
    law3_rad = audit_newton_third_law(c_rad["K_pair"], c_rad["n_nodes"])

    sig_r = spec_rad["leading_abscissa_s1"]
    sig_m = spec_mod["leading_abscissa_s1"]
    rel_diff = abs(sig_m - sig_r) / max(abs(sig_r), 1e-12)

    return {
        "dz_ground_m": float(zs[1] - zs[0]),
        "radar_sigma_max_s1": sig_r,
        "model_sigma_max_s1": sig_m,
        "abscissa_rel_diff": float(rel_diff),
        "abscissa_holds": bool(rel_diff < 0.25),
        "radar_eig_residual": spec_rad["leading_eig_residual"],
        "model_eig_residual": spec_mod["leading_eig_residual"],
        "newton_3_max_res": law3_rad["max_pair_residual"],
        "radar_eigs_real": spec_rad["eigenvalues_real"],
        "radar_eigs_imag": spec_rad["eigenvalues_imag"],
        "model_eigs_real": spec_mod["eigenvalues_real"],
        "model_eigs_imag": spec_mod["eigenvalues_imag"],
    }
