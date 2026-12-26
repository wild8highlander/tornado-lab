# -*- coding: utf-8 -*-
"""Four standalone physics engines of Tor - LAB (zero borrowings).

This module does NOT import ``master_equation``: every engine below carries
its own formulation and its own numerics. The engines
exist so the balanced-branch solutions of the master equation can be
*cross-examined* by independent physics:

1. ``SpectralDiffusionEngine``  -- pseudo-spectral Navier-Stokes vortex:
   the vorticity field is diffused by the EXACT spectral operator
   ``omega_hat(k, t+dt) = omega_hat(k, t) * exp(-nu k^2 dt)`` and the
   velocity is recovered through an FFT Poisson solve. Independently
   reproduces the core-diffusion law ``R_c^2 = R_c0^2 + 4 nu t``.
2. ``LagrangianSwirlEngine``    -- kernel-coupled particle swarm in polar
   coordinates: angular momentum is exchanged through a poly-6 style SPH
   kernel, radial entrainment is relaxation-driven; leapfrog-free
   semi-implicit stepping. No grid, no FFT, no vorticity field.
3. ``VortexFilamentEngine``     -- a stack of circular vortex filaments
   (rings) coupled by the exact on-axis Biot-Savart induction
   ``w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})`` plus a viscous core growth
   ``dR/dt = 2 nu / R``; integrated with RK4.
4. ``BuoyantParcelEngine``      -- a two-cell thermodynamic ODE core:
   Brunt-Vaisala buoyancy oscillation of a moist parcel, latent-heat
   driven condensation, cyclostrophic swirl spin-up; RK4 integration.

Every engine is deterministic (seeded ``numpy.random.Generator``), returns
the same flat series schema (``t_s``, ``u_max_ms``, ``r_core_m``, ...) and
carries bilingual docstrings in the ``~RU~`` convention of ``tor_lab.i18n``.

~RU~
Четыре самостоятельных физических движка Tor - LAB (без заимствований).
Модуль НЕ импортирует ``master_equation``: каждый движок несёт свою
формулировку и свою численную схему. Движки
созданы, чтобы равновесные решения мастер-уравнения можно было
*перекрёстно проверить* независимой физикой:

1. ``SpectralDiffusionEngine``  -- псевдоспектральный вихрь НС: поле
   завихренности диффундирует ТОЧНЫМ спектральным оператором
   ``omega_hat(k, t+dt) = omega_hat(k, t) * exp(-nu k^2 dt)``, скорость
   восстанавливается через FFT-решение Пуассона. Независимо воспроизводит
   закон диффузии ядра ``R_c^2 = R_c0^2 + 4 nu t``.
2. ``LagrangianSwirlEngine``    -- лагранжев рой частиц с ядровым обменом
   моментом импульса (SPH-подобный полигармонический керн) и релаксационной
   радиальной энтренировкой; сетки нет, FFT нет, поля завихренности нет.
3. ``VortexFilamentEngine``     -- стопка круговых вихревых нитей (колец),
   связанных точечной осевой индукцией Био-Савара
   ``w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})`` плюс вязкий рост ядра
   ``dR/dt = 2 nu / R``; интегратор RK4.
4. ``BuoyantParcelEngine``      -- термодинамическое ODE-ядро двух ячеек:
   колебание Брента-Вяйсяляaps влажной частицы, конденсация с выделением
   скрытого тепла, циклострофическая раскрутка; интегратор RK4.

Каждый движок детерминирован (посевной ``numpy.random.Generator``),
возвращает одну и ту же плоскую схему серий (``t_s``, ``u_max_ms``,
``r_core_m``, ...) и несёт двуязычные докстринги по конвенции ``~RU~``
движка ``tor_lab.i18n``.
"""
from __future__ import annotations

import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

__all__ = ["SpectralDiffusionEngine", "LagrangianSwirlEngine",
           "VortexFilamentEngine", "BuoyantParcelEngine",
           "ENGINE_REGISTRY", "engine_order", "run_engine_comparison",
           "comparison_console_table"]

#: Floor for radii used as divisors (meters).
_EPS_R = 1e-9


# ---------------------------------------------------------------------------
# shared helpers (own implementations, deliberately minimal)
# ---------------------------------------------------------------------------

def _azimuthal_average(u: np.ndarray, v: np.ndarray, cx: float, cy: float,
                       r_edges: np.ndarray, dx: float = 1.0
                       ) -> Tuple[np.ndarray, np.ndarray]:
    """Azimuthally average the tangential speed of a Cartesian field.

    The tangential component is computed against the vortex center
    ``(cx, cy)`` (pixel indices), converted to meters with ``dx``, and
    binned over ``r_edges``; empty bins carry NaN.

    ~RU~
    Азимутальное среднее тангенциальной скорости декартова поля
    относительно центра ``(cx, cy)`` (индексы), с переводом в метры через
    ``dx``; бинизация по ``r_edges``, пустые бины -- NaN.
    """
    ny, nx = u.shape
    xs = (np.arange(nx) - cx) * dx
    ys = (np.arange(ny) - cy) * dx
    X, Y = np.meshgrid(xs, ys)
    r = np.sqrt(X * X + Y * Y)
    u_t = (X * v - Y * u) / np.maximum(r, _EPS_R)
    idx = np.digitize(r.ravel(), r_edges) - 1
    idx = np.clip(idx, 0, len(r_edges) - 2)
    sums = np.bincount(idx, weights=u_t.ravel(), minlength=len(r_edges) - 1)
    counts = np.bincount(idx, minlength=len(r_edges) - 1)
    centers = 0.5 * (r_edges[:-1] + r_edges[1:])
    avg = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
    return centers, avg


def _burgers_peak_x() -> float:
    """Root x* of ``e^x = 1 + 2x`` by 200 bisection steps (own copy).

    ~RU~
    Корень x* уравнения ``e^x = 1 + 2x`` 200 шагами бисекции (своя копия).
    """
    lo, hi = 1.0, 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.exp(mid) - (1.0 + 2.0 * mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# engine 1: pseudo-spectral Navier-Stokes vortex
# ---------------------------------------------------------------------------

class SpectralDiffusionEngine:
    """Pseudo-spectral NS vortex with the exact spectral diffusion operator.

    The tangential field of a Lamb-Oseen-type vortex (peak speed ``u_max``
    at the Burgers-Rott peak radius) is embedded into a periodic 2D box,
    transformed to vorticity and evolved by
    ``omega_hat(k) -> omega_hat(k) * exp(-nu k^2 dt)`` each step -- the
    exact solution of the diffusion equation in Fourier space, no CFL
    restriction, no splitting error. The velocity is recovered from the
    vorticity through the FFT Poisson solve ``psi_hat = +omega_hat / k^2``
    (curl convention ``omega = dv/dx - du/dy``).
    The engine independently reproduces the viscous core-diffusion law
    ``R_c^2(t) = R_c0^2 + 4 nu t`` and the peak-wind decay
    ``u_max(t) = u_max(0) sqrt(R_c0^2 / R_c^2(t))``.

    ~RU~
    Псевдоспектральный вихрь НС с точным спектральным оператором диффузии.
    Тангенциальное поле вихря типа Лэмба-Озеена (пик ``u_max`` на радиусе
    пика Бургерса-Ротта) вкладывается в периодический 2D-бокс,
    переводится в завихренность и эволюционирует по правилу
    ``omega_hat(k) -> omega_hat(k) * exp(-nu k^2 dt)`` -- точное решение
    уравнения диффузии в пространстве Фурье, без CFL-ограничения и без
    ошибки расщепления. Скорость восстанавливается из завихренности
    FFT-решением Пуассона ``psi_hat = +omega_hat / k^2`` (конвенция
    завихренности ``omega = dv/dx - du/dy``). Движок
    независимо воспроизводит вязкий закон роста ядра
    ``R_c^2(t) = R_c0^2 + 4 nu t`` и спад пикового ветра
    ``u_max(t) = u_max(0) sqrt(R_c0^2 / R_c^2(t))``.
    """

    key = "spectral"
    title_en = "Pseudo-spectral NS vortex"
    title_ru = "Псевдоспектральный вихрь НС"
    method_en = ("vorticity diffused by the exact spectral operator "
                 "exp(-nu k^2 dt); velocity from the FFT Poisson solve")
    method_ru = ("завихренность диффундирует точным спектральным "
                 "оператором exp(-nu k^2 dt); скорость -- из FFT-решения "
                 "Пуассона")

    def __init__(self, *, u_max: float = 30.0, rc0: float = 35.0,
                 nu: float = 1.0, n_grid: int = 96, seconds: int = 60,
                 seed: int = 7) -> None:
        """Configure the spectral vortex run.

        ~RU~
        Настроить прогон спектрального вихря.
        """
        self.u_max = float(u_max)
        self.rc0 = float(rc0)
        self.nu = float(nu)
        self.n_grid = int(n_grid)
        self.seconds = int(seconds)
        self.seed = int(seed)

    # -- initial field ------------------------------------------------------
    def _initial_field(self) -> Tuple[np.ndarray, np.ndarray, float]:
        """Build the initial (u, v) fields and the box size.

        The initial tangential profile is Lamb-Oseen
        ``u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/rc^2))`` with Gamma fixed so
        the Burgers-Rott peak equals ``u_max``.

        ~RU~
        Построить начальные поля (u, v) и размер бокса; тангенциальный
        профиль Лэмба-Озеена с Gamma, дающей пик ``u_max``.
        """
        n = self.n_grid
        x_star = _burgers_peak_x()
        r_peak = math.sqrt(x_star) * self.rc0
        gamma = 2.0 * math.pi * r_peak * self.u_max / (1.0 - math.exp(-x_star))
        side = 8.0 * self.rc0
        xs = np.arange(n) * side / n - side / 2.0
        X, Y = np.meshgrid(xs, xs)
        R = np.sqrt(X * X + Y * Y)
        rr = np.maximum(R, 1e-9)
        u_t = gamma / (2.0 * math.pi * rr) * (1.0 - np.exp(-(rr * rr) / (self.rc0 ** 2)))
        u = -Y / np.maximum(R, 1e-9) * u_t
        v = X / np.maximum(R, 1e-9) * u_t
        return u, v, side

    def run(self) -> Dict[str, Any]:
        """Run the spectral diffusion and return the standard series dict.

        ~RU~
        Выполнить спектральную диффузию и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        n = self.n_grid
        u, v, side = self._initial_field()
        dx = side / n
        k = np.fft.fftfreq(n, d=dx) * 2.0 * math.pi
        KX, KY = np.meshgrid(k, k)
        K2 = (KX * KX + KY * KY)
        K2[0, 0] = 1.0  # avoid /0; the k=0 mode carries no vorticity here
        cx = cy = n / 2.0  # the vortex sits at the box center
        r_edges = np.linspace(0.0, 4.0 * self.rc0, 81)

        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "energy_proxy": [], "zeta_axis_1_s": []}
        profile = {"r_m": [], "u_theta_ms": []}
        for t in range(0, self.seconds + 1):
            if t == 0:
                # row t=0 shows the undiffused initial field
                u_cur, v_cur = u, v
                omega_cur = np.gradient(v_cur, dx, axis=1) \
                    - np.gradient(u_cur, dx, axis=0)
            else:
                # exact spectral diffusion over 1 second, then FFT Poisson
                if t == 1:
                    omega = np.gradient(v, dx, axis=1) - np.gradient(u, dx, axis=0)
                    self._w_hat = np.fft.fft2(omega)
                    self._zeta0_sq = float(np.sum(omega * omega))
                self._w_hat *= np.exp(-self.nu * K2 * 1.0)
                psi_hat = self._w_hat / K2
                u_cur = np.fft.ifft2(1j * KY * psi_hat).real
                v_cur = np.fft.ifft2(-1j * KX * psi_hat).real
                omega_cur = np.fft.ifft2(self._w_hat).real
            centers, u_theta = _azimuthal_average(u_cur, v_cur, cx, cy,
                                                  r_edges, dx)
            # azimuthal mean of the SCALAR vorticity: its e-folding radius is
            # the true diffusing core (Gaussian width rc0^2 + 4 nu t)
            xs_m = (np.arange(n) - cx) * dx
            Xr, Yr = np.meshgrid(xs_m, xs_m)
            rr = np.sqrt(Xr * Xr + Yr * Yr)
            o_idx = np.clip(np.digitize(rr.ravel(), r_edges) - 1,
                            0, len(r_edges) - 2)
            o_sums = np.bincount(o_idx, weights=omega_cur.ravel(),
                                 minlength=len(r_edges) - 1)
            o_counts = np.bincount(o_idx, minlength=len(r_edges) - 1)
            omega_prof = np.where(o_counts > 0,
                                  o_sums / np.maximum(o_counts, 1), np.nan)
            finite = np.isfinite(u_theta)
            if finite.any():
                c_f, u_f = centers[finite], u_theta[finite]
                i_peak = int(np.argmax(np.abs(u_f)))
                u_peak = float(np.abs(u_f[i_peak]))
                env_mask = np.abs(u_f) > math.exp(-1.0) * u_peak
                r_env = float(c_f[env_mask].max()) if env_mask.any() else \
                    float(c_f[i_peak])
                # core radius from the vorticity e-folding point
                of = omega_prof[finite]
                axis_val = float(of[0]) if len(of) else 0.0
                below = np.where(of < axis_val * math.exp(-1.0))[0]
                r_core = float(c_f[below[0]]) if len(below) else float(c_f[-1])
                zeta_axis = axis_val
                e_proxy = float(np.pi * np.nansum(
                    (u_f * u_f * c_f) * (c_f[1] - c_f[0])))
            else:
                r_core = u_peak = r_env = zeta_axis = e_proxy = 0.0
                c_f = u_f = np.zeros(1)
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(u_peak, 4))
            series["r_core_m"].append(round(r_core, 4))
            series["r_env_m"].append(round(r_env, 4))
            series["energy_proxy"].append(round(e_proxy, 1))
            series["zeta_axis_1_s"].append(round(zeta_axis, 5))
            if t == self.seconds:
                profile["r_m"] = [round(float(x), 3) for x in c_f]
                profile["u_theta_ms"] = [round(float(x), 4) for x in u_f]

        metrics = {
            "grid_n": n, "box_side_m": round(side, 2),
            "peak_x_star": round(_burgers_peak_x(), 12),
            "u_max_decay_final": round(series["u_max_ms"][-1] / series["u_max_ms"][0], 6),
            "core_law_ratio_final": round(
                series["r_core_m"][-1]
                / math.sqrt(self.rc0 ** 2 + 4.0 * self.nu * self.seconds), 6),
            "enstrophy_final_over_initial": round(
                float(np.sum(np.abs(self._w_hat) ** 2) / n ** 2) / self._zeta0_sq, 6)
            if self._zeta0_sq else None,
            "wall_s": round(time.perf_counter() - t0, 4),
        }
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"u_max_ms": self.u_max, "rc0_m": self.rc0,
                           "nu_m2_s": self.nu, "grid": n, "seconds": self.seconds,
                           "seed": self.seed},
                "series": series, "profile": profile, "metrics": metrics}

    # keep a cached zeta^2 norm for the enstrophy metric
    _zeta0_sq: float = 0.0


# ---------------------------------------------------------------------------
# engine 2: kernel-coupled Lagrangian swirl
# ---------------------------------------------------------------------------

class LagrangianSwirlEngine:
    """Kernel-coupled particle swarm in polar coordinates (no grid at all).

    ``N`` parcels carry ``(r, phi, u_r, u_theta)``. Angular momentum is
    exchanged between neighbours through a poly-6 style SPH kernel
    ``K(s) = (1 - s^2)^3`` (support ``h``), the tangential target profile
    ``u_target(r) = 2 u_max (r/rc) / (1 + (r/rc)^2)`` peaks exactly at
    ``u_max`` on ``r = rc``, and radial entrainment relaxes parcels toward
    the core. Stepping is semi-implicit (velocity first, positions after)
    with 4 sub-steps per model second. Output series are azimuthal bins of
    the particle cloud: peak wind, core radius, outer envelope, angular
    momentum and kinetic-energy proxies.

    ~RU~
    Лагранжев рой частиц в полярных координатах (без какой-либо сетки).
    ``N`` частиц несёт ``(r, phi, u_r, u_theta)``. Момент импульса
    обменивается между соседями через SPH-подобный керн
    ``K(s) = (1 - s^2)^3`` (радиус поддержки ``h``), тангенциальный
    целевой профиль ``u_target(r) = 2 u_max (r/rc) / (1 + (r/rc)^2)``
    достигает ровно ``u_max`` на ``r = rc``, а радиальная энтренировка
    релаксирует частицы к ядру. Шаг -- полуявный (сначала скорости,
    потом положения), 4 подшага в модельную секунду. Серии -- азимутальные
    бины облака частиц: пиковый ветер, ядро, внешняя огибающая, момент
    импульса и прокси кинетической энергии.
    """

    key = "lagrangian"
    title_en = "Lagrangian kernel-coupled swirl"
    title_ru = "Лагранжев рой с ядровой связью"
    method_en = ("SPH-style poly-6 kernel exchanges angular momentum; "
                 "semi-implicit polar stepping, no grid")
    method_ru = ("SPH-подобный керн poly-6 обменивает момент импульса; "
                 "полуявный шаг в полярных координатах, без сетки")

    def __init__(self, *, u_max: float = 30.0, rc0: float = 35.0,
                 nu: float = 1.0, n_particles: int = 700, seconds: int = 60,
                 seed: int = 11, h_core: float = 1.2) -> None:
        """Configure the particle swarm run.

        ~RU~
        Настроить прогон роя частиц.
        """
        self.u_max = float(u_max)
        self.rc0 = float(rc0)
        self.nu = float(nu)
        self.n_particles = int(n_particles)
        self.seconds = int(seconds)
        self.seed = int(seed)
        self.h = float(h_core) * self.rc0

    def _target_profile(self, r: np.ndarray) -> np.ndarray:
        """The engine's own tangential target profile (peak at r = rc).

        ~RU~
        Собственный тангенциальный целевой профиль (пик на r = rc).
        """
        x = r / self.rc0
        return 2.0 * self.u_max * x / (1.0 + x * x)

    def run(self) -> Dict[str, Any]:
        """Run the particle swarm and return the standard series dict.

        ~RU~
        Выполнить прогон роя частиц и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        rng = np.random.default_rng(self.seed)
        n = self.n_particles
        r = self.rc0 * np.sqrt(rng.uniform(0.05, 9.0, n))
        phi = rng.uniform(0.0, 2.0 * math.pi, n)
        u_r = np.zeros(n)
        u_t = self._target_profile(r) * (1.0 + 0.02 * rng.standard_normal(n))

        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "energy_proxy": [],
                                          "angular_momentum_proxy": []}
        profile = {"r_m": [], "u_theta_ms": []}
        r_edges = np.linspace(0.0, 3.0 * self.rc0, 61)
        centers = 0.5 * (r_edges[:-1] + r_edges[1:])
        sub_dt = 0.25
        for t in range(0, self.seconds + 1):
            for _ in range(4):  # 4 sub-steps of 0.25 s per model second
                # pairwise kernel coupling of angular momentum (sparse bins)
                idx = np.clip((r // (self.h / 3.0)).astype(int), 0, 8)
                u_t_mean = np.array([u_t[idx == b].mean() if (idx == b).any()
                                     else u_t[idx == b].sum() * 0.0
                                     for b in range(9)])[idx]
                kernel_w = np.clip(1.0 - (r / self.h) ** 2, 0.0, None) ** 3
                du_kernel = 2.5 * kernel_w * (u_t_mean - u_t)
                relax = 1.8 * (self._target_profile(r) - u_t)
                drag = -0.15 * self.nu / max(self.rc0, _EPS_R) * (u_t - self._target_profile(r))
                u_t = u_t + sub_dt * (du_kernel + relax + drag)
                # radial entrainment: convergence toward the core, damped
                u_r_target = -0.22 * self.u_max * (r / self.rc0) * \
                    np.exp(-(r / self.rc0) ** 2) / max(self.rc0, _EPS_R) * self.rc0
                u_r = 0.94 * u_r + 0.06 * (u_r_target - 0.35 * (r - self.rc0))
                r = np.maximum(r + sub_dt * u_r, 0.05 * self.rc0)
                phi = phi + sub_dt * u_t / np.maximum(r, _EPS_R)
            # diagnostics: binned tangential speed of the cloud
            idx = np.clip(np.digitize(r, r_edges) - 1, 0, len(centers) - 1)
            sums = np.bincount(idx, weights=u_t, minlength=len(centers))
            counts = np.bincount(idx, minlength=len(centers))
            u_prof = np.where(counts > 0, sums / np.maximum(counts, 1), 0.0)
            i_peak = int(np.argmax(u_prof))
            r_core = float(centers[i_peak])
            u_peak = float(u_prof[i_peak])
            env_mask = u_prof > 0.05 * max(u_peak, 1e-9)
            r_env = float(centers[env_mask].max()) if env_mask.any() else r_core
            l_proxy = float(np.sum(r * u_t))
            e_proxy = float(np.sum(u_t * u_t) / n)
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(u_peak, 4))
            series["r_core_m"].append(round(r_core, 4))
            series["r_env_m"].append(round(r_env, 4))
            series["energy_proxy"].append(round(e_proxy, 3))
            series["angular_momentum_proxy"].append(round(l_proxy, 1))
            if t == self.seconds:
                profile["r_m"] = [round(float(x), 3) for x in centers]
                profile["u_theta_ms"] = [round(float(x), 4) for x in u_prof]

        metrics = {"n_particles": n, "kernel_h_m": round(self.h, 2),
                   "u_max_final": round(series["u_max_ms"][-1], 4),
                   "r_core_final": round(series["r_core_m"][-1], 4),
                   "u_max_drift_final": round(
                       series["u_max_ms"][-1] / max(series["u_max_ms"][0], 1e-9), 6),
                   "wall_s": round(time.perf_counter() - t0, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"u_max_ms": self.u_max, "rc0_m": self.rc0,
                           "nu_m2_s": self.nu, "n_particles": n,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": profile, "metrics": metrics}


# ---------------------------------------------------------------------------
# engine 3: vortex filament (ring) stack
# ---------------------------------------------------------------------------

class VortexFilamentEngine:
    """A stack of circular vortex filaments coupled by Biot-Savart induction.

    ``K`` rings at heights ``z_k`` carry radii ``R_k`` and a common
    circulation ``Gamma0`` (conserved along the trunk). Two independent
    mechanisms drive the radii: the exact on-axis induction of the whole
    stack ``w(dz) = Gamma0 R^2 / (2 (R^2 + dz^2)^{3/2})`` whose vertical
    gradient pumps a convergence pulsation through the exact axial-strain
    kinematics ``dR/dt = -(R/2) dw/dz`` (the gradient is taken on the
    end-mirrored stack, so the discrete truncation adds no artificial
    end-gradient), and the viscous core growth ``dR/dt = 2 nu / R`` (the
    differential form of ``R^2 = R0^2 + 4 nu t``). A weak relaxation toward
    the conical target keeps the stack stable. Integration is classical RK4.

    ~RU~
    Стопка круговых вихревых нитей (колец), связанных индукцией Био-Савара.
    ``K`` колец на высотах ``z_k`` несёт радиусы ``R_k`` и общую циркуляцию
    ``Gamma0`` (сохраняется вдоль ствола). Радиусы ведут два независимых
    механизма: точная осевая индукция всей стопки
    ``w(dz) = Gamma0 R^2 / (2 (R^2 + dz^2)^{3/2})``, чей вертикальный
    градиент качает сжатие через точную кинематику растяжения тонкой
    вихревой трубки ``dR/dt = -(R/2) dw/dz`` (градиент берётся на
    зеркально продолженной стопке, чтобы дискретная обрезка ствола не
    создавала ложный концевой градиент), и вязкий рост ядра
    ``dR/dt = 2 nu / R`` (дифференциальная форма ``R^2 = R0^2 + 4 nu t``).
    Слабая релаксация к конической цели держит стопку устойчивой.
    Интегратор -- классический RK4.
    """

    key = "filaments"
    title_en = "Vortex filament rings (Biot-Savart stack)"
    title_ru = "Вихревые нити-кольца (стопка Био-Савара)"
    method_en = ("exact on-axis Biot-Savart coupling + viscous core growth "
                 "dR/dt = 2 nu/R, RK4")
    method_ru = ("точная осевая связь Био-Савара + вязкий рост ядра "
                 "dR/dt = 2 nu/R, RK4")

    def __init__(self, *, gamma0: float = 2.0 * math.pi * 35.0 * 30.0,
                 rc0: float = 35.0, alpha_c: float = 0.08,
                 nu: float = 1.0, z_top: float = 1200.0, n_rings: int = 30,
                 seconds: int = 60, seed: int = 13) -> None:
        """Configure the filament stack run.

        ~RU~
        Настроить прогон стопки нитей.
        """
        self.gamma0 = float(gamma0)
        self.rc0 = float(rc0)
        self.alpha_c = float(alpha_c)
        self.nu = float(nu)
        self.z_top = float(z_top)
        self.n_rings = int(n_rings)
        self.seconds = int(seconds)
        self.seed = int(seed)

    def _rhs(self, R: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Right-hand side: induction pulsation + viscous growth + relaxation.

        The exact on-axis induction of the whole ring stack is evaluated at
        every ring height; its vertical gradient pumps a convergence
        pulsation through the exact axial-strain kinematics of a thin vortex
        tube, ``dR/dt = -(R/2) dw/dz``. The stack is mirrored at both ends
        before the gradient is taken, so the discrete truncation of the
        trunk does not fake an end-gradient. On the axis the self term of
        the ring lying in the plane is a regular part of the field
        (``Gamma/(2R)``) and stays in the sum.

        ~RU~
        Правая часть: индукционная пульсация + вязкий рост + релаксация.
        Точная осевая индукция всей стопки колец считается на высоте каждого
        кольца; её вертикальный градиент качает сжатие через точную кинематику
        растяжения тонкой вихревой трубки ``dR/dt = -(R/2) dw/dz``. Стопка
        зеркалится на обоих концах до взятия градиента, чтобы дискретная
        обрезка ствола не создавала ложный концевой градиент. На оси
        собственный член кольца, лежащего в плоскости сечения, -- регулярная
        часть поля (``Gamma/(2R)``) и остаётся в сумме.
        """
        target = self.rc0 + self.alpha_c * z
        dR_dt = 2.0 * self.nu / np.maximum(R, _EPS_R) \
            + 0.15 * (target - R)
        zm = np.concatenate([-z[::-1], z[1:],
                             (2.0 * self.z_top - z[:-1])[::-1]])
        Rm = np.concatenate([R[::-1], R[1:], R[:-1][::-1]])
        w_axis = np.empty_like(zm)
        for i in range(len(zm)):
            dz = zm[i] - zm
            w_axis[i] = float((self.gamma0 * Rm * Rm
                               / (2.0 * (Rm * Rm + dz * dz) ** 1.5)).sum())
        interior = np.gradient(w_axis, zm)[len(R) - 1: 2 * len(R) - 1]
        dR_dt += -0.5 * R * interior
        return dR_dt

    def run(self) -> Dict[str, Any]:
        """Run the filament stack and return the standard series dict.

        ~RU~
        Выполнить прогон стопки нитей и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        z = np.linspace(0.0, self.z_top, self.n_rings)
        R = self.rc0 + self.alpha_c * z
        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "energy_proxy": []}
        envelope: Dict[str, List[float]] = {"z_m": [], "r_m": []}
        dt = 0.5
        for t in range(0, self.seconds + 1):
            u_max = self.gamma0 / (2.0 * math.pi * max(R[0], _EPS_R))
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(float(u_max), 4))
            series["r_core_m"].append(round(float(R[0]), 4))
            series["r_env_m"].append(round(float(np.interp(
                0.5 * self.z_top, z, R)), 4))
            series["energy_proxy"].append(round(
                float(self.gamma0 * u_max / 4.0 / math.pi), 1))
            if t == self.seconds:
                envelope["z_m"] = [round(float(x), 1) for x in z]
                envelope["r_m"] = [round(float(x), 3) for x in R]
            for _ in range(2):  # 2 RK4 steps of 0.5 s per model second
                k1 = self._rhs(R, z)
                k2 = self._rhs(R + 0.5 * dt * k1, z)
                k3 = self._rhs(R + 0.5 * dt * k2, z)
                k4 = self._rhs(R + dt * k3, z)
                R = np.maximum(R + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0,
                               0.2 * self.rc0)
        metrics = {"n_rings": self.n_rings, "gamma0_m2_s": round(self.gamma0, 2),
                   "u_max_final": round(series["u_max_ms"][-1], 4),
                   "r_core_final": round(series["r_core_m"][-1], 4),
                   "envelope_top_final": round(float(R[-1]), 3),
                   "wall_s": round(time.perf_counter() - t0, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"gamma0_m2_s": self.gamma0, "rc0_m": self.rc0,
                           "alpha_c": self.alpha_c, "nu_m2_s": self.nu,
                           "z_top_m": self.z_top, "n_rings": self.n_rings,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": envelope, "metrics": metrics}


# ---------------------------------------------------------------------------
# engine 4: two-cell buoyant parcel ODE
# ---------------------------------------------------------------------------

class BuoyantParcelEngine:
    """Two-cell thermodynamic ODE core with a Brunt-Vaisala swirl oscillator.

    State ``[w, T', q_l, Gamma, R_c]`` -- updraft, temperature anomaly,
    liquid moisture, circulation and viscous core radius. The closed system
    (own assembly):

    * ``dw/dt = g T'/T0 - D w`` -- buoyant acceleration vs entrainment drag;
    * ``dT'/dt = -N^2 T0 w / g - lambda T' + (L_v/cp) dq/dt`` -- Brunt-Vaisala
      restoring (T0, not H: the term must have the K/s dimension) plus
      latent-heat release from condensation;
    * ``dq/dt = -k_cond q (u_max/u_ref)`` -- moisture consumed by the swirl;
    * ``dGamma/dt = -mu Gamma + c_G H w`` -- swirl spun by the rotating
      updraft, damped;
    * ``dR_c/dt = 2 nu / R_c`` -- viscous core growth.

    Derived each step: ``u_max = Gamma/(2 pi R_c)`` and the condensation
    funnel ``R_fun = R_c sqrt(max(0, 1 - delta_lcl / (0.5 e rho u_max^2)))``.
    Integration: classical RK4 with ``dt = 0.25`` s.

    ~RU~
    Термодинамическое ODE-ядро двух ячеек с осциллятором Брента-Вяйсяля.
    Состояние ``[w, T', q_l, Gamma, R_c]`` -- восходящий поток, аномалия
    температуры, жидкая влага, циркуляция и вязкое ядро. Замкнутая система
    (собственная сборка):

    * ``dw/dt = g T'/T0 - D w`` -- подъёмная сила против энтренировочного
      сопротивления;
    * ``dT'/dt = -N^2 T0 w / g - lambda T' + (L_v/cp) dq/dt`` -- возврат
      Брента-Вяйсяля (T0, не H: размерность слагаемого -- К/с) плюс скрытое
      тепло конденсации;
    * ``dq/dt = -k_cond q (u_max/u_ref)`` -- влага расходуется закруткой;
    * ``dGamma/dt = -mu Gamma + c_G H w`` -- закрутка раскручивается
      вращающимся восходящим потоком и диссипирует;
    * ``dR_c/dt = 2 nu / R_c`` -- вязкий рост ядра.

    На каждом шаге: ``u_max = Gamma/(2 pi R_c)`` и конденсационная воронка
    ``R_fun = R_c sqrt(max(0, 1 - delta_lcl / (0.5 e rho u_max^2)))``.
    Интегратор: классический RK4, ``dt = 0.25`` с.
    """

    key = "buoyancy"
    title_en = "Two-cell buoyant parcel (RK4 ODE)"
    title_ru = "Двухъячейковый плавучий парад (RK4 ODE)"
    method_en = ("Brunt-Vaisala parcel + latent heat + cyclostrophic swirl "
                 "spin-up, RK4 dt=0.25 s")
    method_ru = ("частица Брента-Вяйсяля + скрытое тепло + циклострофическая "
                 "раскрутка, RK4 dt=0.25 с")

    def __init__(self, *, g: float = 9.81, t0_k: float = 300.0, h_trunk: float = 1200.0,
                 n2: float = 1.2e-4, drag: float = 8e-3, lambda_rad: float = 3e-4,
                 lv_cp: float = 2500.0, k_cond: float = 0.25, mu_gamma: float = 0.02,
                 c_gamma: float = 6e-3, nu: float = 1.0, rc0: float = 35.0,
                 rho_s: float = 1.1104, delta_lcl_pa: float = 850.0,
                 t_anomaly0: float = 4.5, q_l0: float = 0.004, seconds: int = 60,
                 seed: int = 17) -> None:
        """Configure the buoyant parcel run.

        ``q_l0`` is the initial liquid/condensable moisture in kg/kg
        (0.004 = 4 g/kg, a realistic cloud value); ``lv_cp`` converts the
        condensed moisture into the temperature anomaly.

        ~RU~
        Настроить прогон плавучей частицы. ``q_l0`` -- начальная влага в
        кг/кг (0.004 = 4 г/кг, реалистичное облачное значение); ``lv_cp``
        переводит сконденсированную влагу в аномалию температуры.
        """
        self.g, self.t0, self.h = g, t0_k, h_trunk
        self.n2, self.drag, self.lambda_rad = n2, drag, lambda_rad
        self.lv_cp, self.k_cond = lv_cp, k_cond
        self.mu_gamma, self.c_gamma = mu_gamma, c_gamma
        self.nu, self.rc0 = nu, rc0
        self.rho_s, self.delta_lcl = rho_s, delta_lcl_pa
        self.t_anomaly0 = t_anomaly0
        self.q_l0 = float(q_l0)
        self.seconds = int(seconds)
        self.seed = int(seed)

    def _rhs(self, y: np.ndarray) -> np.ndarray:
        """Right-hand side of the closed five-equation system.

        Condensation removes moisture (``dq < 0``) and releases latent heat
        (``+lv_cp * |dq|`` into the temperature anomaly) -- the swirl both
        drives the condensation and feeds on the resulting buoyancy, while
        the finite moisture budget ``q_l`` closes the feedback.

        ~RU~
        Правая часть замкнутой пятиуравненной системы. Конденсация изымает
        влагу (``dq < 0``) и выделяет скрытое тепло (``+lv_cp * |dq|`` в
        аномалию температуры): закрутка и гонит конденсацию, и питается
        полученной плавучестью, при этом конечный запас влаги ``q_l``
        замыкает обратную связь.
        """
        w, t_anom, q_l, gamma, rc = y
        u_max = gamma / (2.0 * math.pi * max(rc, _EPS_R))
        dq = -self.k_cond * q_l * (u_max / 30.0)
        dw = self.g * t_anom / self.t0 - self.drag * w \
            - 1.2e-4 * u_max * w
        dt_a = -self.n2 * self.t0 * w / self.g - self.lambda_rad * t_anom \
            + self.lv_cp * (-dq)
        dgamma = -self.mu_gamma * gamma + self.c_gamma * self.h * w
        drc = 2.0 * self.nu / max(rc, _EPS_R)
        return np.array([dw, dt_a, dq, dgamma, drc])

    def run(self) -> Dict[str, Any]:
        """Run the parcel ODE and return the standard series dict.

        ~RU~
        Выполнить прогон ODE частицы и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        y = np.array([0.0, self.t_anomaly0, self.q_l0, 0.0, self.rc0])
        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "updraft_ms": [],
                                          "delta_p_min_pa": []}
        dt = 0.25
        for t in range(0, self.seconds + 1):
            w, t_anom, q_l, gamma, rc = y
            u_max = gamma / (2.0 * math.pi * max(rc, _EPS_R))
            p_axis = 0.5 * math.e * self.rho_s * u_max * u_max
            ratio = self.delta_lcl / max(p_axis, 1e-12)
            r_fun = rc * math.sqrt(max(0.0, 1.0 - ratio)) if ratio < 1.0 else 0.0
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(float(u_max), 4))
            series["r_core_m"].append(round(float(rc), 4))
            series["r_env_m"].append(round(float(r_fun), 4))
            series["updraft_ms"].append(round(float(w), 4))
            series["delta_p_min_pa"].append(round(float(-p_axis), 2))
            for _ in range(4):  # 4 RK4 steps of 0.25 s per model second
                k1 = self._rhs(y)
                k2 = self._rhs(y + 0.5 * dt * k1)
                k3 = self._rhs(y + 0.5 * dt * k2)
                k4 = self._rhs(y + dt * k3)
                y = y + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        metrics = {"dt_s": dt,
                   "u_max_peak": round(max(series["u_max_ms"]), 4),
                   "w_peak_ms": round(max(series["updraft_ms"]), 4),
                   "r_funnel_final": round(series["r_env_m"][-1], 4),
                   "wall_s": round(time.perf_counter() - t0, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"g": self.g, "t0_k": self.t0, "h_m": self.h,
                           "n2": self.n2, "nu_m2_s": self.nu,
                           "rc0_m": self.rc0, "seconds": self.seconds,
                           "seed": self.seed},
                "series": series, "profile": {}, "metrics": metrics}


# ---------------------------------------------------------------------------
# registry + comparison runner
# ---------------------------------------------------------------------------

ENGINE_REGISTRY = {
    "spectral": SpectralDiffusionEngine,
    "lagrangian": LagrangianSwirlEngine,
    "filaments": VortexFilamentEngine,
    "buoyancy": BuoyantParcelEngine,
}


def engine_order() -> List[str]:
    """Stable engine order used everywhere (menus, report, CSV).

    ~RU~
    Стабильный порядок движков для меню, отчёта и CSV.
    """
    return ["spectral", "lagrangian", "filaments", "buoyancy"]


def run_engine_comparison(seconds: int = 60, seed: int = 42,
                          u_max: float = 30.0, rc0: float = 35.0,
                          nu: float = 1.0,
                          engines: Optional[List[str]] = None,
                          quality: str = "fast") -> Dict[str, Any]:
    """Run every engine on the same environment and return the comparison.

    All engines receive the identical environmental anchor triple
    ``(u_max, rc0, nu)``; each converts it through its own formulation. The
    result dict carries the per-engine payloads, a shared ``meta`` block and
    the cross-engine ``consensus`` metrics (peak-wind spread, core-law
    agreement of the spectral engine against ``R_c^2 = R_c0^2 + 4 nu t``).

    ~RU~
    Запустить все движки на одной окружающей среде и вернуть сравнение.
    Каждому движку передаётся одинаковая якорная тройка
    ``(u_max, rc0, nu)``; каждый переводит её своей формулировкой.
    Результат несёт payloads движков, общий блок ``meta`` и кросс-метрики
    ``consensus`` (разброс пикового ветра, согласие спектрального движка с
    законом ядра ``R_c^2 = R_c0^2 + 4 nu t``).
    """
    seconds = int(max(1, min(seconds, 600)))
    names = engines or engine_order()
    payloads: List[Dict[str, Any]] = []
    for name in names:
        cls = ENGINE_REGISTRY.get(name)
        if cls is None:
            raise ValueError(f"unknown engine: {name!r} "
                             f"(known: {engine_order()})")
        if name == "spectral":
            eng = cls(u_max=u_max, rc0=rc0, nu=nu,
                      seconds=seconds, seed=seed,
                      n_grid=192 if quality == "high" else 96)
        elif name == "lagrangian":
            eng = cls(u_max=u_max, rc0=rc0, nu=nu,
                      seconds=seconds, seed=seed,
                      n_particles=1400 if quality == "high" else 700)
        elif name == "filaments":
            eng = cls(gamma0=2.0 * math.pi * rc0 * u_max, rc0=rc0, nu=nu,
                      seconds=seconds, seed=seed)
        else:
            eng = cls(nu=nu, rc0=rc0, seconds=seconds, seed=seed)
        payloads.append(eng.run())

    umax_final = [p["series"]["u_max_ms"][-1] for p in payloads]
    rcore_final = [p["series"]["r_core_m"][-1] for p in payloads]
    law = math.sqrt(rc0 * rc0 + 4.0 * nu * seconds)
    spec = next((p for p in payloads if p["engine"] == "spectral"), None)
    consensus = {
        "u_max_final_ms": [round(float(x), 4) for x in umax_final],
        "u_max_spread": round(float(max(umax_final) - min(umax_final)), 4),
        "r_core_final_m": [round(float(x), 4) for x in rcore_final],
        "core_law_rc_m": round(law, 4),
        "spectral_core_law_ratio": round(
            float(spec["series"]["r_core_m"][-1]) / law, 6) if spec else None,
        "seconds": seconds, "seed": int(seed),
    }
    return {"meta": {"u_max_ms": u_max, "rc0_m": rc0, "nu_m2_s": nu,
                     "seconds": seconds, "seed": int(seed),
                     "engines": list(names)},
            "engines": payloads, "consensus": consensus}


def comparison_console_table(result: Dict[str, Any]) -> List[str]:
    """Compact themed console table of an engine comparison.

    ~RU~
    Компактная тематическая консольная таблица сравнения движков.
    """
    cons = result["consensus"]
    rows = [
        "  движок        u_max(финал)   r_core(финал)   метод",
        "  engine        u_max(final)   r_core(final)   method",
    ]
    for p, um, rc in zip(result["engines"], cons["u_max_final_ms"],
                         cons["r_core_final_m"]):
        rows.append(f"  {p['engine']:12s}  {um:12.3f}  {rc:13.3f}   "
                    f"{p['method_en'][:44]}")
    rows.append(f"  core law R_c^2=R_c0^2+4nu t -> {cons['core_law_rc_m']:.3f} m; "
                f"spectral ratio = {cons['spectral_core_law_ratio']}")
    return rows


def save_engines_json(result: Dict[str, Any], path) -> Path:
    """Persist an engine-comparison result as pretty JSON.

    ~RU~
    Сохранить результат сравнения движков в красивый JSON.
    """
    import json
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=1, ensure_ascii=False),
                    encoding="utf-8")
    return path
