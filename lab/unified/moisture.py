"""Moist thermodynamic extension of the SI finite-volume branch (Stage 6, max-physics lane).

The dry dynamical core of ``lab/atmospheric_fv.py`` is verified and is left
untouched.  This module adds the physical effects the Stage-6 roadmap lists as
out of scope but the repository's own observed data can support, using only
formulas already referenced by the repository's documentation:

1. **Water vapour from the observed dewpoint** (``moisture=True``).  The
   curated OUN 72357 sounding carries ``dewpoint_c``; the vapour mixing ratio
   follows from the standard Clausius–Clapeyron saturation formula
   (Bolton 1980, Tetens form):

       e_s(T) = 611.2 * exp(17.67 (T - 273.15) / (T - 29.65))   [Pa]
       r_v    = eps * e / (p - e),          eps = R_d / R_v = 0.622

2. **Moist-air buoyancy (virtual-temperature formulation)**.  The dry core
   keeps ``p = rho R_d T``; vapour and condensate mass enter through the
   density factor applied to the gravity source:

       rho_moist = rho_d (1 + r_v + r_c)
       p         = rho_d R_d T (1 + r_v / eps)
       =>  rho_moist = rho_eos * beta,   beta = (1 + r_v + r_c) / (1 + r_v / eps)

   ``beta < 1`` for unsaturated vapour (buoyant) and ``beta > 1`` when the
   condensate load dominates (precipitation loading).  The gravity source is
   ``-beta rho g`` and the well-balanced correction is recomputed with the
   same ``beta`` background profile, so the resting moist observed atmosphere
   stays an *exact* discrete equilibrium (tested).

3. **Warm-cloud saturation adjustment with latent heat** (``condensation``).
   Classic Kessler-style bulk adjustment, operator-split once per RK2 step:
   supersaturated vapour condenses ``dc = r_v - r_vs(T, p)`` and releases

       L_v(T) = (2500.8 - 2.36 (T - 273.15)) * 1e3   [J kg^-1]

   into the total-energy equation; subsaturated condensate evaporates with
   the same latent coefficient (cooling).  Total water ``r_v + r_c`` is
   conserved exactly.  No hydrometeor sedimentation, no ice phase: the model
   domain top is 3 km and the observed 12 UTC profile is warmer than 0 degC
   throughout, so a warm-rain-only closure is internally consistent for the
   coupled Moore configuration.

4. **Observed environment wind and the storm-relative moving frame**
   (``ambient_wind=True``).  The curated sounding carries
   ``wind_direction_deg`` (meteorological convention: direction the wind
   blows *from*) and ``wind_speed_m_s``.  The horizontally uniform profile

       u_obs = -speed * sin(dir),   v_obs = -speed * cos(dir)

   fills ``q_ambient`` (so the linearized characteristic lateral boundaries
   feed the observed base-state wind — the ROADMAP R2 "inflow from the R1
   base state" mechanism) and is added to the phi-seed initial field.  A
   storm-following frame subtracts the constant frame velocity
   (``frame_velocity_east_ms`` / ``frame_velocity_north_ms``), giving the
   storm-relative inflow used by the R2 seed protocol.  An optional
   ``frame_bearing_deg`` rotates the phi-seed pattern into the track frame
   (exact periodic resampling), and ``seed_cyclonic`` flips the seed's
   dominant central circulation to the positive (cyclonic) vertical-vorticity
   sense expected for a Northern-Hemisphere tornado.

Water budgets are transported as conservative tracers ``rho * r_v`` and
``rho * r_c`` with the same first-order upwind finite-volume machinery and
face velocities the momentum transport uses.

Known, documented approximations: vapour mass is not carried inside the
dynamic density (it enters through ``beta``); the latent-heating mass basis
is the dry-core density (relative error O(q), a few percent); first-order
operator splitting of the adjustment; first-order upwind tracer transport;
first-order splitting keeps the latent source frozen across both RK2 stages.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

from atmospheric_fv import AtmosphericFiniteVolume, _resolve_data_path

# Moisture constants (Bolton 1980 / standard warm-cloud bulk values).
EPSILON = 287.05 / 461.495          # R_d / R_v, dimensionless
R_VAPOR_J_KG_K = 461.495            # water vapour gas constant [J kg^-1 K^-1]
LATENT_HEAT_REF_J_KG = 2_500_800.0  # L_v at 0 degC [J kg^-1]
LATENT_HEAT_SLOPE_J_KG_K = 2370.0   # |dL_v/dT| [J kg^-1 K^-1]
WATER_DENSITY_KG_M3 = 1000.0        # for the column-water diagnostics

MOIST_DEFAULTS: Dict[str, Any] = {
    "moisture": False,
    "condensation": True,
    "ambient_wind": False,
    "frame_velocity_east_ms": 0.0,
    "frame_velocity_north_ms": 0.0,
    "frame_bearing_deg": None,
    "seed_cyclonic": False,   # False preserves the dry parent's seed bit-for-bit
}


def saturation_vapour_pressure_pa(temperature_k):
    """Bolton (1980) Tetens-form saturation vapour pressure over liquid water [Pa]."""
    tc = np.asarray(temperature_k, dtype=float) - 273.15
    return 611.2 * np.exp(17.67 * tc / (tc + 243.5))


def mixing_ratio_from_dewpoint(dewpoint_k, pressure_pa):
    """Vapour mixing ratio r = eps e(Td) / (p - e(Td)) [kg/kg, per unit dry air]."""
    e = saturation_vapour_pressure_pa(dewpoint_k)
    return EPSILON * e / (np.asarray(pressure_pa, dtype=float) - e)


def latent_heat_vaporization_j_kg(temperature_k):
    """Temperature-dependent latent heat of vaporization of liquid water."""
    return LATENT_HEAT_REF_J_KG - LATENT_HEAT_SLOPE_J_KG_K * (np.asarray(temperature_k, dtype=float) - 273.15)


def moist_density_factor(r_v: np.ndarray, r_c: np.ndarray) -> np.ndarray:
    """Virtual-density factor beta = (1 + r_v + r_c) / (1 + r_v / eps).

    Converts the dry-core equation-of-state density ``rho_eos = p / (R_d T)``
    into the moist-air density gravity acts on.  ``beta = 1`` exactly when the
    air is dry, so the dry solver is recovered bit-for-bit.
    """
    return (1.0 + r_v + r_c) / (1.0 + r_v / EPSILON)


def load_moisture_profile(csv_path: str | Path, utc: Optional[str] = None) -> Dict[str, Any]:
    """Load the observed dewpoint profile as a vapour mixing ratio r(z) [kg/kg].

    Mirrors ``atmospheric_fv.load_sounding_profile`` unit conventions: pressure
    below 2000 means hPa; temperatures below 150 mean Celsius.  Only rows with
    a usable dewpoint are kept; duplicated heights keep their first occurrence.
    """
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"sounding CSV not found: {path}")
    heights, ratios, utcs = [], [], []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        required = ("height_agl_m", "pressure_hpa", "dewpoint_c", "observation_utc")
        missing = [k for k in required if k not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"sounding CSV missing columns {missing}; found {reader.fieldnames}")
        for row in reader:
            if utc and row["observation_utc"] != utc:
                continue
            try:
                z = float(row["height_agl_m"])
                p = float(row["pressure_hpa"])
                td = float(row["dewpoint_c"])
            except (TypeError, ValueError):
                continue
            if p < 2000.0:
                p *= 100.0
            if td < 150.0:
                td += 273.15
            r = float(mixing_ratio_from_dewpoint(td, p))
            if not math.isfinite(r) or r <= 0.0:
                continue
            heights.append(z); ratios.append(r); utcs.append(row["observation_utc"])
    if not heights:
        raise ValueError(f"no usable dewpoint rows matched utc={utc!r} in {path}")
    order = np.argsort(np.asarray(heights), kind="stable")
    z_arr = np.asarray(heights, dtype=float)[order]
    r_arr = np.asarray(ratios, dtype=float)[order]
    _, first = np.unique(z_arr, return_index=True)
    first.sort()
    z_arr, r_arr = z_arr[first], r_arr[first]
    if len(z_arr) < 2:
        raise ValueError("moisture profile needs at least two distinct levels")
    return {
        "height_agl_m": z_arr,
        "mixing_ratio_kg_kg": r_arr,
        "meta": {"observation_utc": str(utc) if utc else str(utcs[order[0]]),
                 "n_levels": int(len(z_arr)),
                 "surface_mixing_ratio_g_kg": float(r_arr[0] * 1000.0),
                 "source": str(path)},
    }


def load_wind_profile(csv_path: str | Path, utc: Optional[str] = None) -> Dict[str, Any]:
    """Load the observed wind profile u(z), v(z) [m s^-1] in earth coordinates.

    Meteorological convention: ``wind_direction_deg`` is the direction the wind
    blows FROM, so u = -speed sin(dir), v = -speed cos(dir) (u east, v north).
    Rows without a wind entry (some surface records) are skipped.
    """
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"sounding CSV not found: {path}")
    heights, us, vs, speeds, dirs, utcs = [], [], [], [], [], []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        required = ("height_agl_m", "wind_direction_deg", "wind_speed_m_s", "observation_utc")
        missing = [k for k in required if k not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"sounding CSV missing columns {missing}; found {reader.fieldnames}")
        for row in reader:
            if utc and row["observation_utc"] != utc:
                continue
            try:
                z = float(row["height_agl_m"])
                dd = float(row["wind_direction_deg"])
                sp = float(row["wind_speed_m_s"])
            except (TypeError, ValueError):
                continue
            rad = math.radians(dd)
            heights.append(z); us.append(-sp * math.sin(rad)); vs.append(-sp * math.cos(rad))
            speeds.append(sp); dirs.append(dd); utcs.append(row["observation_utc"])
    if not heights:
        raise ValueError(f"no wind rows matched utc={utc!r} in {path}")
    order = np.argsort(np.asarray(heights), kind="stable")
    z_arr = np.asarray(heights, dtype=float)[order]
    u_arr = np.asarray(us, dtype=float)[order]
    v_arr = np.asarray(vs, dtype=float)[order]
    _, first = np.unique(z_arr, return_index=True)
    first.sort()
    z_arr, u_arr, v_arr = z_arr[first], u_arr[first], v_arr[first]
    if len(z_arr) < 2:
        raise ValueError("wind profile needs at least two distinct levels")
    return {
        "height_agl_m": z_arr,
        "u_ms": u_arr, "v_ms": v_arr,
        "meta": {"observation_utc": str(utc) if utc else str(utcs[order[0]]),
                 "n_levels": int(len(z_arr)),
                 "surface_wind_speed_ms": float(speeds[order[0]]),
                 "surface_wind_direction_deg": float(dirs[order[0]]),
                 "source": str(path)},
    }


def _bilinear_periodic(field: np.ndarray, tx: np.ndarray, ty: np.ndarray) -> np.ndarray:
    """Bilinear sampling of a square field on its periodic torus."""
    n = field.shape[0]
    x0 = np.floor(tx).astype(int); x1 = (x0 + 1) % n
    y0 = np.floor(ty).astype(int); y1 = (y0 + 1) % n
    wx = tx - x0; wy = ty - y0
    return (field[x0, y0] * (1 - wx) * (1 - wy) + field[x1, y0] * wx * (1 - wy)
            + field[x0, y1] * (1 - wx) * wy + field[x1, y1] * wx * wy)


def _rotate_seed_about_z(u: np.ndarray, angle_deg: float) -> np.ndarray:
    """Rigidly rotate a periodic seed field (3, n, n, n) about z by ``angle_deg``.

    A rigid pattern rotation resamples the field at the rotated-back
    coordinates AND rotates the horizontal vector components; resampling
    alone would rotate the vortex positions while leaving their circulation
    axes fixed, which is not a rotation of the flow.
    """
    a = math.radians(angle_deg)
    n = u.shape[1]
    idx = np.arange(n) + 0.5
    X, Y = np.meshgrid(idx, idx, indexing="ij")
    cx = cy = n / 2.0
    ca, sa = math.cos(-a), math.sin(-a)
    xr = cx + ca * (X - cx) - sa * (Y - cy)
    yr = cy + sa * (X - cx) + ca * (Y - cy)
    tx = np.mod(xr.ravel() - 0.5, n)
    ty = np.mod(yr.ravel() - 0.5, n)
    out = np.empty_like(u)
    for comp in range(u.shape[0]):
        for k in range(u.shape[3]):
            out[comp, :, :, k] = _bilinear_periodic(u[comp, :, :, k], tx, ty).reshape(n, n)
    ux_rot = math.cos(a) * out[0] - math.sin(a) * out[1]
    uy_rot = math.sin(a) * out[0] + math.cos(a) * out[1]
    out[0], out[1] = ux_rot, uy_rot
    return out


class MoistAtmosphericFiniteVolume(AtmosphericFiniteVolume):
    """SI finite-volume branch with observed moisture, latent heating, and
    storm-relative environment wind.  The dry core is untouched; every added
    term is documented in the module docstring and covered by tests."""

    def __init__(self, config: Optional[Dict[str, Any]] = None):
        merged = dict(MOIST_DEFAULTS)
        merged.update(config or {})
        # Flags must exist before super().__init__(): the parent's __init__
        # ends with a diagnostics() call that dispatches to the override below.
        self.moisture_enabled = bool(merged["moisture"])
        self.condensation_enabled = bool(merged["condensation"]) and self.moisture_enabled
        self.ambient_wind_enabled = bool(merged["ambient_wind"])
        self.w_v = None
        self.w_c = None
        super().__init__(merged)
        c = self.config
        if self.moisture_enabled and not c["sounding_csv"]:
            raise ValueError("moisture=True requires an observed sounding (sounding_csv); "
                             "no defensible synthetic moisture profile exists in the archive")
        if self.ambient_wind_enabled and not c["sounding_csv"]:
            raise ValueError("ambient_wind=True requires an observed sounding (sounding_csv)")

        # --- moisture background profile from the observed dewpoint ----------
        self.r_v_bg1: Optional[np.ndarray] = None
        self.moisture_meta: Optional[Dict[str, Any]] = None
        if self.moisture_enabled:
            prof = load_moisture_profile(_resolve_data_path(c["sounding_csv"]),
                                         utc=c["sounding_utc"] or None)
            self.r_v_bg1 = np.interp(self.z, prof["height_agl_m"], prof["mixing_ratio_kg_kg"])
            self.moisture_meta = prof["meta"]

        # --- observed environment wind, storm-relative if a frame is set ----
        self.u_amb1: Optional[np.ndarray] = None
        self.v_amb1: Optional[np.ndarray] = None
        self.wind_meta: Optional[Dict[str, Any]] = None
        if self.ambient_wind_enabled:
            wind = load_wind_profile(_resolve_data_path(c["sounding_csv"]),
                                     utc=c["sounding_utc"] or None)
            self.u_amb1 = np.interp(self.z, wind["height_agl_m"], wind["u_ms"]) - float(c["frame_velocity_east_ms"])
            self.v_amb1 = np.interp(self.z, wind["height_agl_m"], wind["v_ms"]) - float(c["frame_velocity_north_ms"])
            self.wind_meta = dict(wind["meta"])
            self.wind_meta["frame_velocity_east_ms"] = float(c["frame_velocity_east_ms"])
            self.wind_meta["frame_velocity_north_ms"] = float(c["frame_velocity_north_ms"])

        # --- background virtual-density factor and well-balanced gravity ----
        self.beta_bg3 = np.ones_like(self.rho_bg3)
        if self.moisture_enabled:
            beta1 = moist_density_factor(self.r_v_bg1, np.zeros_like(self.r_v_bg1))
            self.beta_bg3 = np.broadcast_to(beta1[None, None, :], self.rho_bg3.shape)
        g = c["gravity_m_s2"]
        # Recompute the well-balanced correction with the moist gravity factor:
        # force = -beta rho g + (bg_div + beta_bg rho_bg g) vanishes identically
        # on the resting moist state, exactly like the dry parent identity.
        self._moist_gravity_correction = self._background_pressure_divergence() + self.beta_bg3 * self.rho_bg3 * g

        # --- water tracers ---------------------------------------------------
        self.w_v = self.rho_bg3 * (self.r_v_bg1[None, None, :] if self.moisture_enabled else 0.0)
        self.w_c = np.zeros_like(self.w_v)
        # Frozen-per-step sources (operator splitting): tracer mass rates
        # [kg m^-3 s^-1] and the latent energy rate [W m^-3].
        self._src_v = np.zeros_like(self.w_v)
        self._src_c = np.zeros_like(self.w_c)
        self._latent_rate = np.zeros_like(self.w_v)
        self._w_v_rhs = np.zeros_like(self.w_v)
        self._w_c_rhs = np.zeros_like(self.w_c)
        self._current_dt = 0.0
        self.condensation_total_kg_m2 = 0.0   # cumulative net condensation, column mean
        self.latent_energy_total_j_m3 = 0.0   # cumulative latent energy, volume mean

        # --- ambient state carries the observed (storm-relative) wind --------
        self.q_ambient = self._conservative(self.rho_bg3, self._ambient_wind_field(), self.p_bg3)

        self.q = self._moist_initial_state()
        self.history = [self.diagnostics()]

    # ---------------------------------------------------------------- helpers
    def _ambient_wind_field(self) -> np.ndarray:
        """Horizontally uniform observed wind profile (storm-relative); zeros without ambient_wind."""
        wind = np.zeros((3, *self.rho_bg3.shape))
        if self.ambient_wind_enabled and self.u_amb1 is not None:
            wind[0] = np.broadcast_to(self.u_amb1[None, None, :], self.rho_bg3.shape)
            wind[1] = np.broadcast_to(self.v_amb1[None, None, :], self.rho_bg3.shape)
        return wind

    def _moist_initial_state(self) -> np.ndarray:
        """Parent phi-seed (optionally rotated and flipped cyclonic) + environment wind.

        Mirrors the parent's interpolation and taper exactly, so with the
        moisture keys unset the dry parent's initial state is recovered.
        """
        c = self.config
        seed_n = 32
        seed_cfg = {"grid": seed_n, "steps": 0,
                    "radial_inflow": c["radial_inflow"], "updraft": c["updraft"],
                    "circulation_scale": c["circulation_scale"], "tornado_seed": c["tornado_seed"],
                    "seed": c["seed"]}
        from boussinesq import BoussinesqTornadoSimulation
        seed_sim = BoussinesqTornadoSimulation(seed_cfg)
        u0 = seed_sim.grid.velocity(seed_sim.u_hat) * c["velocity_scale_ms"]

        if c.get("seed_cyclonic"):
            # NH tornado vorticity is cyclonic (positive vertical vorticity):
            # flip the whole seed pattern when its central circulation is not.
            wz_seed = seed_sim.grid.vorticity(seed_sim.u_hat)[2]
            center = tuple(slice(s // 2 - 4, s // 2 + 4) for s in wz_seed.shape)
            if float(np.mean(wz_seed[center])) < 0.0:
                u0 = -u0

        angle = c.get("frame_bearing_deg")
        if angle is not None:
            u0 = _rotate_seed_about_z(u0, float(angle) - 90.0)

        tx = np.arange(c["nx"]) * seed_n / c["nx"]
        ty = np.arange(c["ny"]) * seed_n / c["ny"]
        tz = (np.arange(c["nz"]) + 0.5) * seed_n / c["nz"] + seed_n / 2.0
        from atmospheric_fv import _interp_periodic_axis
        u = _interp_periodic_axis(u0, tx, 1)
        u = _interp_periodic_axis(u, ty, 2)
        u = _interp_periodic_axis(u, tz, 3)

        wx = np.sin(np.pi * (np.arange(c["nx"]) + 0.5) / c["nx"]) ** 0.5
        wy = np.sin(np.pi * (np.arange(c["ny"]) + 0.5) / c["ny"]) ** 0.5
        wz = np.sin(np.pi * (np.arange(c["nz"]) + 0.5) / c["nz"]) ** 0.5
        taper = wx[:, None, None] * wy[None, :, None] * wz[None, None, :]
        u *= taper[None, ...]
        u = u + self._ambient_wind_field()

        rho = self.rho_bg3.copy()
        p = self.p_bg3.copy()
        return self._conservative(rho, u, p)

    def _tracer_rhs(self, vel: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Conservative first-order upwind transport of (rho r_v, rho r_c).

        Uses the same pad / face-average / divergence pattern as the parent's
        viscous loop, so the scalar transport sees exactly the velocity field
        the momentum transport does.  Vertical wall faces are impermeable
        (zero normal flux); lateral faces follow the parent's boundary mode —
        wrap padding on a periodic-horizontal domain, edge padding otherwise,
        so closed domains conserve total water exactly.
        """
        periodic = bool(self.config.get("periodic_horizontal", False))
        lateral_mode = "wrap" if periodic else "edge"
        outs = []
        for tracer in (self.w_v, self.w_c):
            total = np.zeros_like(tracer)
            for axis, h in enumerate(self.spacing):
                mode = lateral_mode if axis < 2 else "edge"
                t_pad = np.pad(tracer, [(1, 1) if j == axis else (0, 0) for j in range(3)], mode=mode)
                u_pad = np.pad(vel[axis], [(1, 1) if j == axis else (0, 0) for j in range(3)], mode=mode)
                t_lo = np.take(t_pad, range(t_pad.shape[axis] - 1), axis=axis)
                t_hi = np.take(t_pad, range(1, t_pad.shape[axis]), axis=axis)
                v_face = 0.5 * (np.take(u_pad, range(u_pad.shape[axis] - 1), axis=axis)
                                + np.take(u_pad, range(1, u_pad.shape[axis]), axis=axis))
                flux = np.where(v_face >= 0.0, t_lo * v_face, t_hi * v_face)
                if axis == 2:  # impermeable walls
                    flux = np.concatenate([flux[..., :1] * 0.0, flux[..., 1:-1], flux[..., -1:] * 0.0], axis=axis)
                total -= (np.take(flux, range(1, flux.shape[axis]), axis=axis)
                          - np.take(flux, range(flux.shape[axis] - 1), axis=axis)) / h
            outs.append(total)
        return outs[0], outs[1]

    # ------------------------------------------------------------------- rhs
    def rhs(self, q):
        base = super().rhs(q)
        rho, u, p, T = self.primitive(q)
        g = self.config["gravity_m_s2"]
        if self.moisture_enabled:
            # Moist gravity fixup: the parent added (-rho g + corr_p) with beta = 1;
            # replace it with the virtual-density form (see moist_density_factor).
            beta = moist_density_factor(self.w_v / rho, self.w_c / rho)
            delta = (-(beta - 1.0) * rho + (self.beta_bg3 - 1.0) * self.rho_bg3) * g
            base[3] += delta
            base[4] += delta * u[2]
            # Latent heating (frozen across the step) and water-budget transport.
            if self.condensation_enabled:
                base[4] += self._latent_rate
            dv, dc = self._tracer_rhs(u)
            self._w_v_rhs = dv + self._src_v
            self._w_c_rhs = dc + self._src_c
        return base

    def _compute_adjustment_sources(self, dt: float) -> None:
        """Kessler-style warm saturation adjustment as frozen per-step sources.

        Condensation ``dc = r_v - r_vs`` (>= 0) releases ``rho L_v dc / dt``
        into the total-energy equation; evaporation of the available
        condensate does the reverse.  Total water ``r_v + r_c`` is conserved
        exactly.  Computed once per step on the current primitive state
        (first-order splitting; the sources stay frozen across both RK2
        stages).
        """
        self._src_v = np.zeros_like(self.w_v)
        self._src_c = np.zeros_like(self.w_c)
        self._latent_rate = np.zeros_like(self.w_v)
        if not self.condensation_enabled or dt <= 0.0:
            return
        rho, u, p, T = self.primitive(self.q)
        e_s = saturation_vapour_pressure_pa(T)
        r_vs = EPSILON * e_s / np.maximum(p - e_s, 1e-6)
        r_v = self.w_v / rho
        r_c = self.w_c / rho
        deficit = r_v - r_vs
        net = np.where(deficit > 0.0, deficit, 0.0) - np.where(deficit < 0.0, np.minimum(r_c, -deficit), 0.0)
        latent = latent_heat_vaporization_j_kg(T)
        self._latent_rate = rho * latent * net / dt
        self._src_v = -rho * net / dt
        self._src_c = rho * net / dt
        # Cumulative bookkeeping (column-mean condensation [kg m^-2] and
        # volume-mean latent energy [J m^-3] accumulated per step).
        self.condensation_total_kg_m2 += float(np.mean(np.sum(rho * net, axis=2)) * self.dz)
        self.latent_energy_total_j_m3 += float(np.mean(rho * latent * net))

    # -------------------------------------------------------------- stepping
    def step_once(self, dt=None):
        dt = self.stable_dt() if dt is None else float(dt)
        if dt <= 0:
            raise ValueError("dt must be positive")
        self._current_dt = dt
        self._compute_adjustment_sources(dt)
        # RK2 (Heun) on the combined state: dynamics from the parent rhs,
        # water budgets from the same-stage tracer transport.
        q0 = self.q
        wv0, wc0 = self.w_v, self.w_c
        k1q = self.rhs(q0)
        k1v, k1c = self._w_v_rhs, self._w_c_rhs
        q1 = q0 + dt * k1q
        self.primitive(q1)
        self.w_v, self.w_c = wv0 + dt * k1v, wc0 + dt * k1c
        k2q = self.rhs(q1)
        k2v, k2c = self._w_v_rhs, self._w_c_rhs
        qn = 0.5 * (q0 + q1 + dt * k2q)
        self.primitive(qn)
        # Heun update for the tracers, same form as the parent's q update:
        # w_{n+1} = w_n + dt/2 (k1 + k2).
        wvn = wv0 + 0.5 * dt * (k1v + k2v)
        wcn = wc0 + 0.5 * dt * (k1c + k2c)
        self.w_v, self.w_c = np.maximum(wvn, 0.0), np.maximum(wcn, 0.0)
        self.q = qn
        self.time += dt
        d = self.diagnostics()
        d["dt_s"] = dt
        d["cfl_estimate"] = self.cfl_number(dt)
        self.history.append(d)
        return d

    # ------------------------------------------------------------ diagnostics
    def moisture_diagnostics(self) -> Dict[str, Any]:
        if not self.moisture_enabled or self.w_v is None:
            return {"moisture_enabled": False}
        rho, u, p, T = self.primitive(self.q)
        r_v = self.w_v / rho
        r_c = self.w_c / rho
        beta = moist_density_factor(r_v, r_c)
        return {
            "moisture_enabled": True,
            "condensation_enabled": bool(self.condensation_enabled),
            "surface_mixing_ratio_g_kg": float(np.mean(r_v[:, :, 0]) * 1000.0),
            "mixing_ratio_min_g_kg": float(np.min(r_v) * 1000.0),
            "mixing_ratio_max_g_kg": float(np.max(r_v) * 1000.0),
            "condensate_max_g_kg": float(np.max(r_c) * 1000.0),
            "column_water_vapour_mm": float(np.mean(np.sum(rho * r_v, axis=2) * self.dz / WATER_DENSITY_KG_M3 * 1000.0)),
            "column_condensate_mm": float(np.mean(np.sum(rho * r_c, axis=2) * self.dz / WATER_DENSITY_KG_M3 * 1000.0)),
            "condensation_total_kg_m2": float(self.condensation_total_kg_m2),
            "latent_energy_total_j_m3": float(self.latent_energy_total_j_m3),
            "beta_min": float(np.min(beta)),
            "beta_max": float(np.max(beta)),
            "wind_profile": (dict(self.wind_meta) if self.wind_meta else None),
            "moisture_profile": (dict(self.moisture_meta) if self.moisture_meta else None),
        }

    def diagnostics(self):
        d = super().diagnostics()
        d.update(self.moisture_diagnostics())
        return d

    # ----------------------------------------------------------------- export
    def export_fields(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        rho, u, p, T = self.primitive()
        payload = dict(x=self.x, y=self.y, z=self.z, rho=rho, u=u[0], v=u[1], w=u[2],
                       pressure=p, temperature=T, time_s=np.asarray(self.time),
                       config_json=np.asarray(json.dumps(self.config, sort_keys=True)),
                       units=np.asarray("SI: m, s, kg, K, Pa"))
        if self.moisture_enabled:
            payload["mixing_ratio_vapour_kg_kg"] = self.w_v / rho
            payload["mixing_ratio_condensate_kg_kg"] = self.w_c / rho
            payload["virtual_density_factor"] = moist_density_factor(self.w_v / rho, self.w_c / rho)
        np.savez_compressed(path, **payload)
        return path

    def export_dict(self):
        payload = super().export_dict()
        if self.moisture_enabled:
            payload.setdefault("limitations", []).append(
                "moisture is a warm-cloud bulk saturation adjustment (no ice, no sedimentation); "
                "vapour mass enters buoyancy through the virtual-density factor, not the dynamic density; "
                "first-order operator splitting and first-order upwind tracer transport")
        return payload
