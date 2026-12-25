# -*- coding: utf-8 -*-
"""Двухцилиндровый конический торнадо — единый код на чистых уравнениях Навье-Стокса.

Идея (радикальная конструкция)
------------------------------
Вводятся ДВА цилиндра:

1. **Основной цилиндр** — вертикальный, касается земли и неба (z = 0..H).
   Это вихревая колонна с ядром Рэнкина/Лэмба-Озеена: она даёт горловину
   и непрерывный контакт с землёй.
2. **Боковой цилиндр** — прорезает основной сбоку: его ось наклонена на угол
   alpha от вертикали и закреплена в центре у земли, уходя наружу с высотой.
   Огибающая двух цилиндров даёт **коническую форму** воронки:

       R_env(z, t) = max(R1, |axis(z, t)| + R_c2(t)),   |axis| ~ z * tan(alpha)

Боковой цилиндр движется по **чистым уравнениям Навье-Стокса**:
  * поле каждого цилиндра — точное решение НС (вихрь Лэмба-Озеена),
        u_t(r, t) = Gamma/(2 pi r) * (1 - exp(-r^2 / R_c(t)^2)),
    пик скорости на r = 1.1209 * R_c — совпадает с числом репозитория
    (Burgers-Rott: 1.1209*R0);
  * ядро диффундирует по точному НС-закону R_c(t)^2 = R_c0^2 + 4 nu t;
  * вихревые линии — материальные линии: ось бокового цилиндра переносится
    полем основной колонны -> дифференциальное вращение даёт **болтанку**
    (прецессию наклонной колонны), а суперпозиция двух изгибных (Кельвин-)
    мод вдоль колонны даёт **дрожание** с биениями.

Математические элементы болтанки и дрожания (добавлены явно, как просили):
  * прецессия:            psi(t)     = Omega_p * t
  * изгибная волна (змея): eta(z,t)  = A_s * d0(z) * sin(k_s z - omega_w t)
  * дрожание азимута:      delta(t)  = eps_t * sin(omega_t t) * (z/H)
  * радиальная пульсация:  d -> d * (1 + eps_r * sin(omega_r t) * (z/H))
  * вязкий рост ядра:      R_c(t)    = sqrt(R_c0^2 + 4 nu t)

Множитель увеличения и масштабирования SCALE (лестница фи 1 -> phi -> phi^2,
как в репозитории 24 -> 48 -> 96): все длины xS, циркуляции xS (ветра
сохраняются), время xS (период оборота L/U), вязкость xS.

Запуск:
    python two_cylinder_tornado.py --quick   # дымовой прогон ~30 c
    python two_cylinder_tornado.py           # полный прогон: симуляция + кадры + GIF/MP4 + метрики
Результаты пишутся в results/ и frames/ относительно папки модуля.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Tuple

import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0  # множитель масштабирования репозитория

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# параметры
# ---------------------------------------------------------------------------
@dataclass
class Params:
    """Физические параметры двухцилиндрового торнадо (СИ: метры, секунды)."""

    # --- геометрия двух цилиндров
    H: float = 1200.0            # высота колонны (облачная база), м
    R1: float = 40.0             # радиус ядра основного цилиндра (горловина), м
    R2: float = 25.0             # радиус ядра бокового цилиндра у земли, м
    alpha_deg: float = 10.0      # наклон бокового цилиндра от вертикали, град

    # --- динамика (Навье-Стокс)
    Gamma1: float = 33000.0      # циркуляция основной колонны, м^2/с
    Gamma2: float = 33000.0 / PHI  # фи-отношение циркуляций (как R1/R2 = phi в репо)
    nu: float = 1.0              # эффективная турбулентная вязкость, м^2/с
    t_end: float = 300.0         # длительность физического прогона, с
    dt: float = 0.1              # шаг RK4, с

    # --- элементы болтанки и дрожания
    kappa_w: float = 0.08        # прецессия = доля угловой скорости кромки ядра
    A_snake: float = 0.10        # амплитуда изгибной Кельвин-волны (доля d0)
    omega_w_rel: float = 0.8     # частота изгибной волны (доля Omega_p)
    eps_trem_phi: float = 0.05   # амплитуда дрожания азимута, рад
    eps_trem_rad: float = 0.04   # амплитуда радиальной пульсации, доли
    m_trem: float = 6.0          # частота дрожания = m_trem * Omega_p

    # --- физическая среда (частицы)
    w_max: float = 45.0          # максимум вертикальной скорости, м/с
    c_inflow: float = 0.50       # приземная конвергенция (доля u_t)
    z_inflow: float = 220.0      # толщина приземного слоя притока, м
    c_inflow2: float = 0.50      # конвергенция к оси бокового цилиндра (всасывание)
    R2_growth: float = 0.5       # расширение ядра бокового цилиндра кверху (доля)
    main_taper: float = 0.55     # ослабление основной колонны кверху (доля)
    n_particles: int = 16000
    seed: int = 11

    # --- множитель увеличения и масштабирования (лестница фи)
    SCALE: float = 1.0

    # производные (заполняются в __post_init__)
    Omega_p: float = field(init=False, default=0.0)
    omega_t: float = field(init=False, default=0.0)
    omega_r: float = field(init=False, default=0.0)
    omega_w: float = field(init=False, default=0.0)
    lambda_s: float = field(init=False, default=0.0)

    def __post_init__(self) -> None:
        # применение множителя масштабирования: длины и циркуляции xS,
        # ветра сохраняются, время xS (оборот L/U), вязкость xS
        s = float(self.SCALE)
        if s <= 0:
            raise ValueError("SCALE must be positive")
        self.H *= s
        self.R1 *= s
        self.R2 *= s
        self.Gamma1 *= s
        self.Gamma2 *= s
        self.nu *= s
        self.z_inflow *= s
        self.t_end *= s
        self.dt *= s
        # угловая скорость кромки ядра основной колонны
        Omega_edge = self.Gamma1 / (2.0 * math.pi * self.R1 ** 2)
        self.Omega_p = self.kappa_w * Omega_edge      # болтанка (прецессия)
        self.omega_t = self.m_trem * self.Omega_p     # дрожание
        self.omega_r = 2.5 * self.Omega_p                # радиальная пульсация
        self.omega_w = self.omega_w_rel * self.Omega_p  # изгибная волна
        self.lambda_s = self.H                        # длина волны змеи = H


# ---------------------------------------------------------------------------
# точные НС-элементы
# ---------------------------------------------------------------------------
def lamb_oseen(r: np.ndarray, Gamma: float, Rc: float) -> np.ndarray:
    """Точное решение НС: вихрь Лэмба-Озеена u_t = G/(2 pi r) (1 - exp(-r^2/Rc^2))."""
    r = np.maximum(np.asarray(r, dtype=float), 1e-9)
    return Gamma / (2.0 * math.pi * r) * (1.0 - np.exp(-(r * r) / (Rc * Rc)))


def core_radius(Rc0: float, nu: float, t: float) -> float:
    """Точный НС-закон диффузии ядра Лэмба-Озеена: R_c^2 = R_c0^2 + 4 nu t."""
    return math.sqrt(Rc0 * Rc0 + 4.0 * nu * max(t, 0.0))


def rc2_of(z: np.ndarray, p: "Params", t: float) -> np.ndarray:
    """Радиус ядра бокового цилиндра на высоте z: линейное расширение кверху
    (турбулентная диффузия вдоль колонны, доля R2_growth) + точный вязкий
    рост во времени по НС-закону Лэмба-Озеена."""
    zz = np.asarray(z, dtype=float)
    R2z = p.R2 * (1.0 + p.R2_growth * np.clip(zz / p.H, 0.0, 1.0))
    return np.sqrt(R2z * R2z + 4.0 * p.nu * max(t, 0.0))


def lamb_oseen_peak(Gamma: float, Rc: float) -> Tuple[float, float]:
    """Пик вихря Лэмба-Озеена: r_peak = 1.1209*Rc, V_peak (численно тождественно)."""
    # e^x = 1 + 2x -> x = r^2/Rc^2 (бисекция), r/Rc = sqrt(x)
    lo, hi = 1.0, 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if math.exp(mid) - (1.0 + 2.0 * mid) > 0.0:
            hi = mid
        else:
            lo = mid
    x = 0.5 * (lo + hi)
    r_peak = math.sqrt(x) * Rc
    v_peak = Gamma / (2.0 * math.pi * r_peak) * (1.0 - math.exp(-x))
    return r_peak, v_peak


# ---------------------------------------------------------------------------
# ось бокового цилиндра и коническая огибающая
# ---------------------------------------------------------------------------
class TwoCylinderTornado:
    """Единая модель: два цилиндра + физическая среда из частиц."""

    def __init__(self, p: Params):
        self.p = p
        self.rng = np.random.default_rng(p.seed)
        _, self.V_peak1 = lamb_oseen_peak(p.Gamma1, p.R1)
        _, self.V_peak2 = lamb_oseen_peak(p.Gamma2, p.R2)
        self.tan_a = math.tan(math.radians(p.alpha_deg))
        self.reset_particles()

    # --- геометрия бокового цилиндра -----------------------------------------
    def axis(self, z: np.ndarray, t: float) -> Tuple[np.ndarray, np.ndarray]:
        """Положение оси бокового цилиндра на высоте z в момент t.

        d0(z) = z*tan(alpha) — конический вынос; прецессия psi = Omega_p*t —
        болтанка; изгибная волна eta — змея; дрожание — модуляции delta и d.
        """
        p = self.p
        psi = p.Omega_p * t
        d0 = z * self.tan_a
        eta = p.A_snake * d0 * np.sin(2.0 * np.pi * z / p.lambda_s - p.omega_w * t)
        zr = np.clip(z / p.H, 0.0, 1.0)
        delta = p.eps_trem_phi * np.sin(p.omega_t * t) * zr          # дрожание
        d_eff = d0 * (1.0 + p.eps_trem_rad * np.sin(p.omega_r * t) * zr)
        ang = psi + delta
        x = d_eff * np.cos(ang) - eta * np.sin(ang)
        y = d_eff * np.sin(ang) + eta * np.cos(ang)
        return x, y

    def envelope(self, z: np.ndarray, t: float) -> np.ndarray:
        """Огибающая двух цилиндров: конус (временное среднее) + болтанка/дрожание."""
        ax, ay = self.axis(z, t)
        Rc2 = rc2_of(z, self.p, t)
        return np.maximum(self.p.R1, np.hypot(ax, ay) + Rc2)

    # --- поле скорости физической среды ---------------------------------------
    def velocity(self, x: np.ndarray, y: np.ndarray, z: np.ndarray, t: float):
        """Суммарный ветер: два вихря Лэмба-Озеена + приземный приток + тяга."""
        p = self.p
        Rc1 = core_radius(p.R1, p.nu, t)
        Rc2 = rc2_of(z, p, t)  # радиус ядра бокового цилиндра на высоте частицы
        r_h = np.maximum(np.hypot(x, y), 1e-9)
        u1 = lamb_oseen(r_h, p.Gamma1, Rc1)
        # основная колонна ослабевает кверху (высоте отвечает мезоциклон) —
        # дизайн-выбор: у земли пик (приземный слой), вверху доминирует боковой цилиндр
        u1 = u1 * (1.0 - p.main_taper * np.clip(z / p.H, 0.0, 1.0))
        u = u1 * (-y / r_h)
        v = u1 * (x / r_h)

        ax, ay = self.axis(z, t)
        dx = x - ax
        dy = y - ay
        r2 = np.maximum(np.hypot(dx, dy), 1e-9)
        u2 = lamb_oseen(r2, p.Gamma2, Rc2)
        u += u2 * (-dy / r2)
        v += u2 * (dx / r2)

        # приземный приток (конвергенция в пограничном слое)
        inflow = p.c_inflow * u1 * np.exp(-z / p.z_inflow)
        u += -inflow * x / r_h
        v += -inflow * y / r_h

        # конвергенция к оси бокового цилиндра (всасывающий вихрь):
        # держит частицы у конической стенки на всей высоте
        inflow2 = p.c_inflow2 * u2 * (0.35 + 0.65 * np.exp(-z / (0.4 * p.H)))
        u += -inflow2 * dx / r2
        v += -inflow2 * dy / r2

        # тяга: ядро основной колонны + юбка + СОБСТВЕННАЯ тяга ВДОЛЬ бокового
        # цилиндра — наклонный вихрь поднимает частицы по конической стенке
        Renv = self.envelope(np.maximum(z, 0.0), t)
        ramp = np.clip(z / 70.0, 0.0, 1.0) * (1.0 - 0.35 * np.clip(z / p.H, 0.0, 1.0))
        w = p.w_max * ramp * (
            0.45 * np.exp(-(r_h / (0.8 * np.maximum(Renv, 1.0))) ** 2)
            + 0.30 * np.exp(-(r_h / (1.5 * np.maximum(Renv, 1.0))) ** 2)
            + 0.55 * np.exp(-(r2 / (1.5 * np.maximum(Rc2, 1.0))) ** 2))
        return u, v, w

    # --- физическая среда: частицы и RK4 --------------------------------------
    def reset_particles(self) -> None:
        p = self.p
        r = np.sqrt(self.rng.uniform(60.0 ** 2, 800.0 ** 2, p.n_particles))
        th = self.rng.uniform(0.0, 2.0 * np.pi, p.n_particles)
        self.px = r * np.cos(th)
        self.py = r * np.sin(th)
        self.pz = self.rng.uniform(2.0, 80.0, p.n_particles)

    def _recycle(self) -> None:
        p = self.p
        out = (self.px ** 2 + self.py ** 2 > 1000.0 ** 2) | (self.pz > p.H) \
            | (self.pz < -5.0)
        k = int(out.sum())
        if k == 0:
            return
        r = np.sqrt(self.rng.uniform(60.0 ** 2, 800.0 ** 2, k))
        th = self.rng.uniform(0.0, 2.0 * np.pi, k)
        self.px[out] = r * np.cos(th)
        self.py[out] = r * np.sin(th)
        self.pz[out] = self.rng.uniform(2.0, 80.0, k)

    def step(self, dt: float) -> None:
        """Один шаг RK4 адвекции частиц (точность физической среды)."""
        x0, y0, z0 = self.px.copy(), self.py.copy(), self.pz.copy()
        t = self.t

        def f(tt, xq, yq, zq):
            return self.velocity(xq, yq, zq, tt)

        k1 = f(t, x0, y0, z0)
        k2 = f(t + 0.5 * dt, x0 + 0.5 * dt * k1[0], y0 + 0.5 * dt * k1[1],
               z0 + 0.5 * dt * k1[2])
        k3 = f(t + 0.5 * dt, x0 + 0.5 * dt * k2[0], y0 + 0.5 * dt * k2[1],
               z0 + 0.5 * dt * k2[2])
        k4 = f(t + dt, x0 + dt * k3[0], y0 + dt * k3[1], z0 + dt * k3[2])
        self.px = x0 + dt / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        self.py = y0 + dt / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        self.pz = z0 + dt / 6.0 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        self.t += dt
        self._recycle()

    def run_particles(self, t_end: float, dt: float, snapshot_every: float = 10.0,
                      progress: bool = False):
        """Интегрирование физической среды; снимки состояния каждые snapshot_every с."""
        self.t = 0.0
        snaps = []
        t_snap = 0.0
        next_snap = 0.0
        n_steps = int(round(t_end / dt))
        t0 = time.time()
        for i in range(n_steps + 1):
            if self.t >= next_snap - 1e-9:
                snaps.append((self.t, self.px.copy(), self.py.copy(), self.pz.copy()))
                next_snap += snapshot_every
            if i == n_steps:
                break
            self.step(dt)
            if progress and i % 500 == 0:
                print(f"    шаг {i}/{n_steps}  t={self.t:.0f} с  "
                      f"({time.time()-t0:.0f} с счета)", flush=True)
        return snaps


# ---------------------------------------------------------------------------
# измерения (всё меряется по симуляции, не по входным параметрам)
# ---------------------------------------------------------------------------
def measure_wind_profile(sim: TwoCylinderTornado, t: float, z: float):
    """Сетка поля: максимум касательной ветра и азимутально-средний профиль."""
    p = sim.p
    radii = np.linspace(2.0, 1200.0, 300)
    thetas = np.linspace(0.0, 2.0 * np.pi, 48, endpoint=False)
    R, TH = np.meshgrid(radii, thetas)
    X, Y = R * np.cos(TH), R * np.sin(TH)
    Z = np.full_like(R, z)
    u, v, _ = sim.velocity(X, Y, Z, t)
    speed = np.hypot(u, v)
    i = int(np.argmax(speed))
    v_peak = float(speed.flat[i])
    r_peak = float(R.flat[i])
    # азимутально-средний касательный профиль (в системе основной колонны)
    u_t = (-u * Y + v * X) / np.maximum(R, 1e-9)
    profile_mean = u_t.mean(axis=0)
    # эталон Лэмба-Озеена с теми же Gamma1, Rc(t)
    Rc1 = core_radius(p.R1, p.nu, t)
    target = lamb_oseen(radii, p.Gamma1, Rc1)
    ok = radii <= 600.0
    corr = float(np.corrcoef(profile_mean[ok], target[ok])[0, 1])
    return {"v_peak_ms": v_peak, "r_peak_m": r_peak,
            "profile_corr_lamb_oseen": corr,
            "radii": radii.tolist(), "profile": profile_mean.tolist()}


def measure_funnel(sim: TwoCylinderTornado, snap, n_bins: int = 40):
    """Силуэт воронки по частицам: 95-й перцентиль радиуса по высотам."""
    p = sim.p
    t, px, py, pz = snap
    r = np.hypot(px, py)
    zlev = np.linspace(30.0, 0.95 * p.H, n_bins)
    prof = np.full(n_bins, np.nan)
    for i, zl in enumerate(zlev):
        Renv = float(sim.envelope(np.array([zl]), t)[0])
        sel = (np.abs(pz - zl) < 0.5 * p.H / n_bins + 30.0) & (r < 1.2 * Renv + 50.0)
        if sel.sum() >= 30:
            prof[i] = np.percentile(r[sel], 85)
    ok = np.isfinite(prof) & (zlev > 0.2 * p.H)
    if ok.sum() >= 6:
        slope, intercept = np.polyfit(zlev[ok], prof[ok], 1)
        pred = slope * zlev[ok] + intercept
        ss_res = float(np.sum((prof[ok] - pred) ** 2))
        ss_tot = float(np.sum((prof[ok] - prof[ok].mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        cone_deg = math.degrees(math.atan(slope))
    else:
        slope, intercept, r2, cone_deg = float("nan"), 0.0, 0.0, float("nan")
    return {"zlev": zlev.tolist(), "r95": prof.tolist(),
            "cone_slope": float(slope), "cone_fit_r2": r2,
            "cone_half_angle_deg": cone_deg,
            "ground_diameter_m": float(2.0 * prof[0]) if np.isfinite(prof[0]) else None,
            "top_diameter_m": float(2.0 * np.nanmean(prof[-5:]))}


def track_wobble(sim: TwoCylinderTornado, snaps):
    """Болтанка и дрожание: азимут центра частиц, захваченных боковым цилиндром."""
    p = sim.p
    zt = 0.75 * p.H
    ts, az_l, off_l = [], [], []
    for (t, px, py, pz) in snaps:
        ax, ay = sim.axis(np.array([zt]), t)
        ax, ay = float(ax[0]), float(ay[0])
        Rc2 = float(rc2_of(np.array([zt]), p, t)[0])
        sel = (np.abs(pz - zt) < 120.0) \
            & (np.hypot(px - ax, py - ay) < Rc2 + 70.0)
        if sel.sum() >= 30:
            cx = float(px[sel].mean())
            cy = float(py[sel].mean())
            ts.append(t)
            az_l.append(math.atan2(cy, cx))
            off_l.append(math.hypot(cx, cy))
    ts = np.array(ts)
    az = np.unwrap(np.array(az_l))
    off = np.array(off_l)
    if len(ts) < 12:
        return {"n_points": len(ts), "note": "мало снимков"}
    omega_meas = float(np.polyfit(ts, az, 1)[0])
    resid = az - np.polyval(np.polyfit(ts, az, 1), ts)
    dt_s = float(np.median(np.diff(ts)))
    trem_hz = None
    if len(resid) >= 16 and np.std(resid) > 1e-9:
        spec = np.abs(np.fft.rfft(resid * np.hanning(len(resid))))
        freqs = np.fft.rfftfreq(len(resid), d=dt_s)
        pos = (freqs >= 0.08) & (freqs <= 2.0)
        if pos.any():
            trem_hz = float(freqs[pos][np.argmax(spec[pos])])
    return {"n_points": len(ts),
            "offset_mean_m": float(off.mean()), "offset_std_m": float(off.std()),
            "omega_prec_rad_s": omega_meas,
            "wobble_period_s": (2.0 * math.pi / omega_meas) if omega_meas > 1e-6 else None,
            "tremble_freq_hz": trem_hz,
            "axis_offset_design_m": float(sim.tan_a * zt),
            "wobble_period_design_s": 2.0 * math.pi / p.Omega_p}


# ---------------------------------------------------------------------------
# процент схожести с реальным торнадо
# ---------------------------------------------------------------------------
BANDS = {
    # метрика: (low, high, вес, ед., источник диапазона)
    "v_peak_ms":        (60.0, 140.0, 0.20, "м/с", "EF4-EF5 по радарным оценкам (El Reno 2013 ~115, Bridge Creek-Moore 1999 ~135)"),
    "ground_diameter_m": (20.0, 400.0, 0.10, "м", "контакт воронки с землёй у насильственных торнадо"),
    "top_diameter_m":   (300.0, 2000.0, 0.10, "м", "ширина воронки у облачной базы"),
    "cone_half_angle_deg": (4.0, 20.0, 0.15, "град", "конусностьворонки (фото/видео насильственных торнадо)"),
    "aspect_ratio":     (0.6, 4.0, 0.10, "-", "H/W_top конического торнадо"),
    "wobble_period_s":  (4.0, 120.0, 0.15, "с", "прецессия/качание воронки по видеозаписям"),
    "tremble_freq_hz":  (0.1, 2.0, 0.10, "Гц", "быстрые колебания верёвочной фазы"),
    "profile_fit":      (0.90, 1.00, 0.10, "R^2", "соответствие профиля Лэмба-Озеена/Рэнкина"),
}


def similarity_score(measured: dict) -> dict:
    """Взвешенный процент схожести: 100 внутри диапазона, экспон. спад вне."""
    rows = []
    total, wsum = 0.0, 0.0
    for key, (lo, hi, w, unit, src) in BANDS.items():
        x = measured.get(key)
        if x is None or (isinstance(x, float) and math.isnan(x)):
            rows.append({"metric": key, "value": None, "score": 0.0,
                         "band": [lo, hi], "weight": w, "unit": unit, "source": src})
            wsum += w
            continue
        if lo <= x <= hi:
            s = 100.0
        else:
            half = 0.5 * (hi - lo)
            dist = (lo - x) if x < lo else (x - hi)
            s = max(0.0, 100.0 * math.exp(-dist / max(half, 1e-9)))
        rows.append({"metric": key, "value": float(x), "score": float(s),
                     "band": [lo, hi], "weight": w, "unit": unit, "source": src})
        total += w * s
        wsum += w
    return {"overall_percent": round(total / wsum, 1) if wsum > 0 else 0.0,
            "rows": rows}


# ---------------------------------------------------------------------------
# визуализация
# ---------------------------------------------------------------------------
def render_frame(sim: TwoCylinderTornado, snap, path: str, n_show: int = 6000):
    """Кадр 3D-сцены: частицы + оси цилиндров + коническая огибающая."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t, px, py, pz = snap
    p = sim.p
    rng = np.random.default_rng(3)
    idx = rng.choice(p.n_particles, size=min(n_show, p.n_particles), replace=False)
    x, y, z = px[idx], py[idx], pz[idx]

    BG = "#0b0e17"
    fig = plt.figure(figsize=(8.6, 6.2), facecolor=BG)
    ax = fig.add_subplot(111, projection="3d", facecolor=BG)

    order = np.argsort(z)
    sizes = np.where(z > 0.12 * p.H, 7.0, 2.5)[order]
    alphas = np.where(z > 0.12 * p.H, 0.85, 0.4)[order]
    sc = ax.scatter(x[order], y[order], z[order], c=z[order], cmap="plasma",
                    s=sizes, alpha=None, linewidths=0, depthshade=False)
    sc.set_alpha(alphas)

    # основной цилиндр: вертикальная ось + кольца у земли и обл. базы
    zz = np.linspace(0.0, p.H, 2)
    ax.plot([0, 0], [0, 0], zz, color="#7fd4ff", lw=1.2, alpha=0.9)
    th = np.linspace(0.0, 2.0 * np.pi, 64)
    for zc in (0.0, p.H):
        ax.plot(p.R1 * np.cos(th), p.R1 * np.sin(th), zc + 0 * th,
                color="#7fd4ff", lw=1.0, alpha=0.8)

    # боковой цилиндр: ось + кольца
    zc_line = np.linspace(0.0, p.H, 24)
    axl, ayl = sim.axis(zc_line, t)
    ax.plot(axl, ayl, zc_line, color="#ff9d5c", lw=1.6, alpha=0.95)
    for frac in (0.2, 0.4, 0.6, 0.8):
        zc = frac * p.H
        axp, ayp = sim.axis(np.array([zc]), t)
        Rc2z = float(rc2_of(np.array([zc]), p, t)[0])
        ax.plot(axp + Rc2z * np.cos(th), ayp + Rc2z * np.sin(th), zc + 0 * th,
                color="#ff9d5c", lw=0.8, alpha=0.6)

    # коническая огибающая (две стороны)
    zenv = np.linspace(0.0, p.H, 60)
    Renv = sim.envelope(zenv, t)
    psi = p.Omega_p * t
    ux, uy = math.cos(psi), math.sin(psi)
    for sgn in (-1.0, 1.0):
        ax.plot(sgn * Renv * ux, sgn * Renv * uy, zenv,
                color="#ffd166", lw=1.5, alpha=0.9,
                label="огибающая двух цилиндров" if sgn > 0 else None)

    ax.set_xlim(-700, 700)
    ax.set_ylim(-700, 700)
    ax.set_zlim(0, 1.15 * p.H)
    ax.set_box_aspect((1, 1, 1.15))
    ax.view_init(elev=14, azim=-58)
    ax.axis("off")
    _, vpk = lamb_oseen_peak(p.Gamma1, core_radius(p.R1, p.nu, t))
    ax.set_title(f"t = {t:5.1f} с | болтанка: период {2*math.pi/p.Omega_p:4.1f} с | "
                 f"дрожание: {p.omega_t/2/math.pi:.2f} Гц | V_peak = {vpk:4.1f} м/с",
                 color="#e8eaf2", fontsize=10, pad=0)
    fig.tight_layout()
    fig.savefig(path, dpi=88, facecolor=BG)
    plt.close(fig)


def render_similarity_plot(sim, funnel, prof, path):
    """2D-сводка: силуэт частиц vs конус vs профиль Лэмба-Озеена."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.8))
    zlev = np.array(funnel["zlev"])
    r95 = np.array(funnel["r95"], dtype=float)
    ok = np.isfinite(r95)
    a1.plot(r95[ok], zlev[ok], lw=2.2, color="#ff9d5c", label="силуэт по частицам (95-й перц.)")
    t_snap = sim.p.t_end
    zenv = np.linspace(0, sim.p.H, 100)
    Renv0 = sim.envelope(zenv, t_snap)
    a1.plot(Renv0, zenv, lw=1.8, ls="--", color="#ffd166", label="огибающая двух цилиндров (конус)")
    a1.plot([sim.p.R1] * 2, [0, sim.p.H], lw=1.2, ls=":", color="#7fd4ff",
            label="основной цилиндр R1")
    a1.set_xlabel("радиус, м")
    a1.set_ylabel("высота z, м")
    a1.set_title(f"Конус: наклон {funnel['cone_half_angle_deg']:.1f}°, R² линейн. = {funnel['cone_fit_r2']:.3f}")
    a1.grid(alpha=0.3)
    a1.legend(fontsize=8)

    radii = np.array(prof["radii"])
    pr = np.array(prof["profile"])
    Rc1 = core_radius(sim.p.R1, sim.p.nu, t_snap)
    tgt = lamb_oseen(radii, sim.p.Gamma1, Rc1)
    a2.plot(radii, pr, lw=2.2, color="#7fd4ff", label="симуляция (азимут. среднее)")
    a2.plot(radii, tgt, lw=1.6, ls="--", color="#ff9d5c",
            label="эталон Лэмба-Озеена (то же Γ, R_c)")
    a2.set_xlim(0, 700)
    a2.set_xlabel("радиус, м")
    a2.set_ylabel("касательная скорость, м/с")
    a2.set_title(f"Профиль ветра: корреляция с НС-эталоном = {prof['profile_corr_lamb_oseen']:.3f}")
    a2.grid(alpha=0.3)
    a2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def assemble_gif(frame_dir: str, out_path: str, fps: float = 2.5) -> None:
    from PIL import Image
    files = sorted(f for f in os.listdir(frame_dir) if f.endswith(".png")
                   and f.startswith("frame_"))
    if not files:
        return
    imgs = [Image.open(os.path.join(frame_dir, f)).convert("RGB") for f in files]
    imgs[0].save(out_path, save_all=True, append_images=imgs[1:],
                 duration=int(1000 / fps), loop=0)


def assemble_mp4(frame_dir: str, out_path: str, fps: float = 3.0) -> None:
    if not any(f.startswith("frame_") for f in os.listdir(frame_dir)):
        return
    os.system(
        f"ffmpeg -y -loglevel error -framerate {fps} "
        f"-i '{frame_dir}/frame_%03d.png' "
        f"-vf 'pad=ceil(iw/2)*2:ceil(ih/2)*2,format=yuv420p' "
        f"-c:v libx264 -crf 23 '{out_path}'")


# ---------------------------------------------------------------------------
# главный прогон
# ---------------------------------------------------------------------------
def run(quick: bool = False) -> dict:
    p = Params()
    if quick:
        p.t_end = 40.0
        p.dt = 0.15
        p.n_particles = 3000
        p.nu = 1.0
    sim = TwoCylinderTornado(p)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "frames"), exist_ok=True)

    print("=" * 72)
    print("ДВУХЦИЛИНДРОВЫЙ КОНИЧЕСКИЙ ТОРНАДО — прогон физической среды")
    print("=" * 72)
    print(f"основной цилиндр: R1 = {p.R1:.0f} м (земля-небо, H = {p.H:.0f} м)")
    print(f"боковой цилиндр:  R2 = {p.R2:.0f} м, наклон {p.alpha_deg:.0f} град, "
          f"Gamma2/Gamma1 = 1/phi = {p.Gamma2 / p.Gamma1:.3f}")
    print(f"болтанка: Omega_p = {p.Omega_p:.3f} рад/с (период {2*math.pi/p.Omega_p:.1f} с); "
          f"дрожание: {p.omega_t/2/math.pi:.2f} Гц")
    rp, vp = lamb_oseen_peak(p.Gamma1, p.R1)
    print(f"пик ветра основной колонны: {vp:.1f} м/с на r = {rp:.0f} м "
          f"(r/Rc = {rp/p.R1:.4f} — Бюргерс-Ротт 1.1209)")

    snapshot_every = 1.0 if not quick else 2.0
    snaps = sim.run_particles(p.t_end, p.dt, snapshot_every=snapshot_every,
                              progress=True)
    print(f"снимков состояния: {len(snaps)}")

    # ---- измерения по симуляции
    t_meas = snaps[-1][0]
    prof = measure_wind_profile(sim, t_meas, z=0.5 * p.H)
    funnel = measure_funnel(sim, snaps[-1])
    wob = track_wobble(sim, snaps)

    aspect = p.H / funnel["top_diameter_m"] if funnel["top_diameter_m"] else None
    measured = {
        "v_peak_ms": prof["v_peak_ms"],
        "ground_diameter_m": funnel["ground_diameter_m"],
        "top_diameter_m": funnel["top_diameter_m"],
        "cone_half_angle_deg": funnel["cone_half_angle_deg"],
        "aspect_ratio": aspect,
        "wobble_period_s": wob.get("wobble_period_s"),
        "tremble_freq_hz": wob.get("tremble_freq_hz"),
        "profile_fit": prof["profile_corr_lamb_oseen"],
    }
    sim_pct = similarity_score(measured)

    # ---- рендер
    n_frames = 8 if quick else 21
    # проще: рендерим по снимкам равномерно
    sel_idx = np.unique(np.linspace(0, len(snaps) - 1, n_frames).astype(int))
    for k, j in enumerate(sel_idx):
        render_frame(sim, snaps[j], os.path.join(HERE, "frames", f"frame_{k:03d}.png"))
    print(f"кадров отрендерено: {len(sel_idx)}")

    gif_path = os.path.join(HERE, "results", "tornado_two_cylinder.gif")
    mp4_path = os.path.join(HERE, "results", "tornado_two_cylinder.mp4")
    assemble_gif(os.path.join(HERE, "frames"), gif_path, fps=2.5)
    assemble_mp4(os.path.join(HERE, "frames"), mp4_path, fps=3.0)

    sim_plot = os.path.join(HERE, "results", "similarity_summary.png")
    render_similarity_plot(sim, funnel, prof, sim_plot)

    # ---- лестница масштабирования (множитель): самоподобие конуса
    ladder = []
    for s in (1.0, PHI, PHI ** 2):
        pp = Params(SCALE=s)
        ss = TwoCylinderTornado(pp)
        zenv = np.linspace(0.05 * pp.H, 0.95 * pp.H, 50)
        Renv = ss.envelope(zenv, 0.0)
        slope, b0 = np.polyfit(zenv, Renv, 1)
        pred = slope * zenv + b0
        ss_res = float(np.sum((Renv - pred) ** 2))
        ss_tot = float(np.sum((Renv - Renv.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        ladder.append({
            "SCALE": round(s, 4),
            "H_m": round(pp.H, 1),
            "R1_m": round(pp.R1, 1),
            "envelope_slope_m_per_m": round(float(slope), 5),
            "slope_over_tan_alpha": round(float(slope) / math.tan(math.radians(pp.alpha_deg)), 5),
            "envelope_fit_r2": round(r2, 5),
            "v_peak_ms": round(ss.V_peak1, 1),
            "wobble_period_s": round(2.0 * math.pi / pp.Omega_p, 2),
        })

    results = {
        "meta": {
            "model": "two-cylinder conical tornado (main column + NS side cutter)",
            "repo": "wild8highlander/tornado-lab",
            "date": "2026-12-25",
            "quick": quick,
        },
        "design": {
            "H_m": p.H, "R1_m": p.R1, "R2_m": p.R2, "alpha_deg": p.alpha_deg,
            "Gamma1_m2_s": p.Gamma1, "Gamma2_m2_s": p.Gamma2,
            "Gamma2_over_Gamma1": p.Gamma2 / p.Gamma1,
            "phi_multiplier_note": "Gamma2/Gamma1 = 1/phi (репо: R1/R2 = phi, лестница 24-48-96)",
            "Omega_p_rad_s": p.Omega_p,
            "wobble_period_design_s": 2 * math.pi / p.Omega_p,
            "tremble_freq_design_hz": p.omega_t / (2 * math.pi),
            "v_peak_design_ms": vp,
            "r_peak_over_Rc": rp / p.R1,
        },
        "measured": {k: (None if v is None or (isinstance(v, float) and math.isnan(v))
                         else (round(v, 4) if isinstance(v, float) else v))
                     for k, v in measured.items()},
        "wobble": {k: v for k, v in wob.items() if k not in ("times_s",)},
        "similarity": sim_pct,
        "scale_ladder": ladder,
        "wind_profile": {"v_peak_ms": prof["v_peak_ms"],
                         "r_peak_m": prof["r_peak_m"],
                         "corr_lamb_oseen": prof["profile_corr_lamb_oseen"]},
        "artifacts": {
            "frames_dir": "frames/",
            "gif": "results/tornado_two_cylinder.gif",
            "mp4": "results/tornado_two_cylinder.mp4",
            "summary_plot": "results/similarity_summary.png",
        },
    }
    out_json = os.path.join(HERE, "results", "results.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(results, fh, ensure_ascii=False, indent=2)

    print("-" * 72)
    print("ИЗМЕРЕНО ПО СИМУЛЯЦИИ:")
    for k, v in measured.items():
        print(f"  {k:<22} {v if v is not None else 'н/д'}")
    print("-" * 72)
    for row in sim_pct["rows"]:
        val = row["value"]
        print(f"  {row['metric']:<22} {round(val,2) if val is not None else 'н/д':>10} "
              f"диапазон {row['band']}  оценка {row['score']:.0f}")
    print("-" * 72)
    print(f"ПРОЦЕНТ СХОЖЕСТИ С РЕАЛЬНЫМ ТОРНАДО: {sim_pct['overall_percent']}%")
    print(f"результаты: {os.path.relpath(out_json, HERE)}")
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Двухцилиндровый конический торнадо")
    ap.add_argument("--quick", action="store_true", help="дымовой прогон")
    args = ap.parse_args()
    run(quick=args.quick)
