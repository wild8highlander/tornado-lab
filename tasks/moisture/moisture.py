"""Observed-moisture extension of the SI finite-volume branch (repository formulas only).

Scope rule for this module: every relation is either

(a) already present in the repository at commit ``96790cf``
    (``lab/atmospheric_fv.py``: ``p = rho R T``, ``dp/dz = -rho g``, the
    Rusanov face flux, the viscous/Fourier closures; ``lab/boussinesq.py``:
    the buoyancy variable ``b``; ``empirical/scripts/prepare_moore_sample.py``:
    the radar beam geometry), or

(b) an algebraic identity applied to columns that are committed in
    ``empirical/data/curated/moore_soundings.csv`` (pressure, height,
    temperature, dewpoint, relative humidity, mixing ratio, wind, theta,
    theta-e, theta-v).

Nothing is imported from the microphysics or thermodynamics literature: the
repository contains no saturation-vapour-pressure formula, no latent-heat
coefficient and no rain-drop constants, so phase changes are not computed.
What the committed data does support is a genuine moist background and a
transported vapour tracer:

1. **Observed water vapour.**  ``r_v(z)`` is the committed
   ``mixing_ratio_g_kg`` column (kg/kg).  It is carried as the conservative
   tracer ``rho r_v`` with the same first-order upwind face fluxes the
   momentum equation uses (``_tracer_rhs``).

2. **Saturation diagnostic.**  Relative humidity is the committed
   ``rh_percent`` column.  Since ``RH = r_v / r_vs`` by definition, the
   saturation mixing ratio of the observed profile is the data identity

       r_vs(z) = r_v(z) / (RH(z) / 100).

   The saturation ratio ``r_v / r_vs`` is reported; no phase change is
   implied by it.

3. **Virtual-temperature buoyancy.**  The committed ``theta_k`` and
   ``theta_v_k`` columns share the same Exner factor at a given pressure, so
   their ratio is the virtual-temperature ratio:

       T_v(z) = T(z) * theta_v(z) / theta(z).

   The moist background density then follows from the repository's own
   ideal-gas law ``p = rho R_d T``:

       rho_v(z) = p(z) / (R_d T_v(z)).

   This is the only moist modification of the dynamical core: the gravity
   source and the well-balanced correction are recomputed on ``rho_v``, so
   the resting observed moist atmosphere is an exact discrete equilibrium
   (tested) while the dry default remains bit-for-bit identical to the
   parent solver.

4. **Storm-relative moving frame.**  The observed environment wind
   (committed ``wind_speed_m_s`` / ``wind_direction_deg`` columns) fills the
   ambient state and the lateral boundaries; subtracting the frame velocity
   derived from the committed SPC/NCEI track records gives the
   storm-relative inflow.  The phi-seed is rotated into the track frame and
   optionally flipped to the cyclonic vorticity sense.

Documented consequences of the scope rule: no condensation, no latent
heating, no precipitation and no ice.  Those processes require formulas the
repository does not contain; importing them would make the result someone
else's calculation rather than this repository's own.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))
from atmospheric_fv import AtmosphericFiniteVolume, _resolve_data_path

MOIST_DEFAULTS: Dict[str, Any] = {
    "moisture": False,
    "ambient_wind": False,
    "frame_velocity_east_ms": 0.0,
    "frame_velocity_north_ms": 0.0,
    "frame_bearing_deg": None,
    "seed_cyclonic": False,   # False preserves the dry parent's seed bit-for-bit
}


# ------------------------------------------------------------------ profiles
def load_moisture_profile(csv_path: str | Path, utc: Optional[str] = None) -> Dict[str, Any]:
    """Load the committed moisture/thermodynamic columns as model profiles.

    Returns ascending-height arrays of pressure [Pa], temperature [K],
    vapour mixing ratio [kg/kg], relative humidity [%], theta [K] and
    theta-v [K].  Unit conversion mirrors ``atmospheric_fv.load_sounding_profile``:
    pressure below 2000 is hPa, temperature below 150 is Celsius.  Rows
    without a usable mixing ratio or relative humidity are skipped;
    duplicated heights keep their first occurrence.
    """
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"sounding CSV not found: {path}")
    heights, pressures, temps, ratios, rhs, thetas, theta_es, theta_vs = [], [], [], [], [], [], [], []
    utcs = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        required = ("height_agl_m", "pressure_hpa", "temperature_c", "mixing_ratio_g_kg",
                    "rh_percent", "theta_k", "theta_v_k", "observation_utc")
        missing = [k for k in required if k not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"sounding CSV missing columns {missing}; found {reader.fieldnames}")
        for row in reader:
            if utc and row["observation_utc"] != utc:
                continue
            try:
                z = float(row["height_agl_m"])
                p = float(row["pressure_hpa"])
                t = float(row["temperature_c"])
                rv = float(row["mixing_ratio_g_kg"]) / 1000.0
                rh = float(row["rh_percent"])
                th = float(row["theta_k"])
                te = float(row["theta_e_k"])
                thv = float(row["theta_v_k"])
            except (TypeError, ValueError):
                continue
            if p < 2000.0:
                p *= 100.0
            if t < 150.0:
                t += 273.15
            if not (math.isfinite(rv) and math.isfinite(rh) and math.isfinite(th)
                    and math.isfinite(te) and math.isfinite(thv)):
                continue
            if rv <= 0.0 or rh <= 0.0 or th <= 0.0 or te <= 0.0 or thv <= 0.0:
                continue
            heights.append(z); pressures.append(p); temps.append(t)
            ratios.append(rv); rhs.append(rh); thetas.append(th)
            theta_es.append(te); theta_vs.append(thv)
            utcs.append(row["observation_utc"])
    if not heights:
        raise ValueError(f"no usable moisture rows matched utc={utc!r} in {path}")
    order = np.argsort(np.asarray(heights), kind="stable")
    z_arr = np.asarray(heights, dtype=float)[order]
    p_arr = np.asarray(pressures, dtype=float)[order]
    t_arr = np.asarray(temps, dtype=float)[order]
    r_arr = np.asarray(ratios, dtype=float)[order]
    rh_arr = np.asarray(rhs, dtype=float)[order]
    th_arr = np.asarray(thetas, dtype=float)[order]
    te_arr = np.asarray(theta_es, dtype=float)[order]
    thv_arr = np.asarray(theta_vs, dtype=float)[order]
    utc_arr = np.asarray(utcs)[order]
    _, first = np.unique(z_arr, return_index=True)
    first.sort()
    z_arr, p_arr, t_arr, r_arr = z_arr[first], p_arr[first], t_arr[first], r_arr[first]
    rh_arr, th_arr = rh_arr[first], th_arr[first]
    te_arr, thv_arr = te_arr[first], thv_arr[first]
    if len(z_arr) < 2:
        raise ValueError("moisture profile needs at least two distinct levels")
    return {
        "height_agl_m": z_arr,
        "pressure_pa": p_arr,
        "temperature_k": t_arr,
        "mixing_ratio_kg_kg": r_arr,
        "relative_humidity_percent": rh_arr,
        "theta_k": th_arr,
        "theta_e_k": te_arr,
        "theta_v_k": thv_arr,
        "meta": {
            "observation_utc": str(utc) if utc else str(utc_arr[0]),
            "n_levels": int(len(z_arr)),
            "surface_mixing_ratio_g_kg": float(r_arr[0] * 1000.0),
            "surface_relative_humidity_percent": float(rh_arr[0]),
            "source": str(path),
        },
    }


def load_wind_profile(csv_path: str | Path, utc: Optional[str] = None) -> Dict[str, Any]:
    """Load the observed wind profile u(z), v(z)  s^-1] in earth coordinates.

    Meteorological convention: ``wind_direction_deg`` is the direction the wind
    blows FROM, so u = -speed sin(dir), v = -speed cos(dir) (u east, v north).
    Rows without a wind entry (some upper-level records) are skipped.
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


# --------------------------------------------------------------- identities
def saturation_mixing_ratio_from_rh(mixing_ratio_kg_kg, relative_humidity_percent):
    """Data identity ``r_vs = r_v / RH`` (RH in percent).

    ``RH = r_v / r_vs`` is the definition of relative humidity in mixing-ratio
    form; both quantities are committed columns, so no vapour-pressure
    formula is needed.
    """
    rh = np.asarray(relative_humidity_percent, dtype=float) / 100.0
    return np.asarray(mixing_ratio_kg_kg, dtype=float) / np.maximum(rh, 1e-12)


def virtual_temperature_ratio(theta_k, theta_v_k):
    """``theta_v / theta = T_v / T`` at a common pressure (Exner factor cancels)."""
    return np.asarray(theta_v_k, dtype=float) / np.asarray(theta_k, dtype=float)


def virtual_temperature_k(temperature_k, theta_k, theta_v_k):
    """``T_v = T * theta_v / theta`` from three committed columns."""
    return np.asarray(temperature_k, dtype=float) * virtual_temperature_ratio(theta_k, theta_v_k)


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
    """SI finite-volume branch with the observed moist background, a vapour
    tracer and the storm-relative environment wind.  The dry core is
    untouched; every added term is documented in the module docstring and
    covered by tests."""

    def __init__(self, config: Optional[Dict[str, Any]] = None):
        merged = dict(MOIST_DEFAULTS)
        merged.update(config or {})
        # Flags must exist before super().__init__(): the parent's __init__
        # ends with a diagnostics() call that dispatches to the override below.
        self.moisture_enabled = bool(merged["moisture"])
        self.ambient_wind_enabled = bool(merged["ambient_wind"])
        self.w_v = None
        self._w_v_rhs = None
        super().__init__(merged)
        c = self.config
        if self.moisture_enabled and not c["sounding_csv"]:
            raise ValueError("moisture=True requires an observed sounding (sounding_csv); "
                             "no defensible synthetic moisture profile exists in the archive")
        if self.ambient_wind_enabled and not c["sounding_csv"]:
            raise ValueError("ambient_wind=True requires an observed sounding (sounding_csv)")

        # --- observed moisture and thermodynamic columns --------------------
        self.r_v_bg1: Optional[np.ndarray] = None
        self.r_vs_bg1: Optional[np.ndarray] = None
        self.rh_bg1: Optional[np.ndarray] = None
        self.theta_bg1: Optional[np.ndarray] = None
        self.theta_v_bg1: Optional[np.ndarray] = None
        self.moisture_meta: Optional[Dict[str, Any]] = None
        if self.moisture_enabled:
            prof = load_moisture_profile(_resolve_data_path(c["sounding_csv"]),
                                         utc=c["sounding_utc"] or None)
            self.r_v_bg1 = np.interp(self.z, prof["height_agl_m"], prof["mixing_ratio_kg_kg"])
            self.rh_bg1 = np.interp(self.z, prof["height_agl_m"], prof["relative_humidity_percent"])
            self.theta_bg1 = np.interp(self.z, prof["height_agl_m"], prof["theta_k"])
            self.theta_v_bg1 = np.interp(self.z, prof["height_agl_m"], prof["theta_v_k"])
            self.r_vs_bg1 = saturation_mixing_ratio_from_rh(self.r_v_bg1, self.rh_bg1)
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

        # --- moist background: virtual temperature from committed columns ---
        # T_v = T * theta_v / theta, then rho = p / (R_d T_v) (repository
        # ideal-gas law).  The dry parent background is kept when moisture is
        # off, so the default run is bit-for-bit the parent.
        if self.moisture_enabled:
            t_v = virtual_temperature_k(self.T_bg, self.theta_bg1, self.theta_v_bg1)
            self.T_bg = t_v
            self.rho_bg = self.p_bg / (self.R * self.T_bg)
            self.T_bg3 = np.broadcast_to(self.T_bg[None, None, :], self.rho_bg3.shape)
            self.p_bg3 = np.broadcast_to(self.p_bg[None, None, :], self.rho_bg3.shape)
            self.rho_bg3 = np.broadcast_to(self.rho_bg[None, None, :], self.p_bg3.shape)
            self.q_ambient = self._conservative(self.rho_bg3, self._ambient_wind_field(), self.p_bg3)
            # Recompute the well-balanced correction on the moist background:
            # force = -rho_v g + (bg_div + rho_v,bg g) vanishes identically on
            # the resting observed moist state, exactly like the dry parent.
            self._hydrostatic_correction = (self._background_pressure_divergence()
                                            + self.rho_bg3 * c["gravity_m_s2"])
            # Conduction acts on T - T_bg; the background is now T_v.
            self._background_conduction = self._conduction_divergence(
                self.T_bg3, c["dynamic_viscosity_pa_s"] * self.cp / c["prandtl"])
            self.q = self._moist_initial_state()
            self.history = [self.diagnostics()]

        # --- water-vapour tracer --------------------------------------------
        if self.moisture_enabled:
            self.w_v = self.rho_bg3 * self.r_v_bg1[None, None, :]
        self._w_v_rhs = np.zeros_like(self.w_v) if self.w_v is not None else None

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

    def _tracer_rhs(self, vel: np.ndarray) -> np.ndarray:
        """Conservative first-order upwind transport of ``rho r_v``.

        Uses the same pad / face-average / divergence pattern as the parent's
        viscous loop, so the scalar transport sees exactly the velocity field
        the momentum transport does.  Vertical wall faces are impermeable
        (zero normal flux); lateral faces follow the parent's boundary mode --
        wrap padding on a periodic-horizontal domain, edge padding otherwise,
        so closed domains conserve total water exactly.
        """
        tracer = self.w_v
        periodic = bool(self.config.get("periodic_horizontal", False))
        lateral_mode = "wrap" if periodic else "edge"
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
        return total

    # ------------------------------------------------------------------- rhs
    def rhs(self, q):
        base = super().rhs(q)
        if self.moisture_enabled and self.w_v is not None:
            rho, u, p, T = self.primitive(q)
            self._w_v_rhs = self._tracer_rhs(u)
        return base

    # -------------------------------------------------------------- stepping
    def step_once(self, dt=None):
        dt = self.stable_dt() if dt is None else float(dt)
        if dt <= 0:
            raise ValueError("dt must be positive")
        if not (self.moisture_enabled and self.w_v is not None):
            return super().step_once(dt)
        # RK2 (Heun) on the combined state: dynamics from the parent rhs,
        # vapour from the same-stage tracer transport.
        q0 = self.q
        wv0 = self.w_v
        k1q = self.rhs(q0)
        k1v = self._w_v_rhs
        q1 = q0 + dt * k1q
        self.primitive(q1)
        self.w_v = wv0 + dt * k1v
        k2q = self.rhs(q1)
        k2v = self._w_v_rhs
        qn = 0.5 * (q0 + q1 + dt * k2q)
        self.primitive(qn)
        # Heun update for the tracer, same form as the parent's q update:
        # w_{n+1} = w_n + dt/2 (k1 + k2).
        self.w_v = np.maximum(wv0 + 0.5 * dt * (k1v + k2v), 0.0)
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
        r_vs = saturation_mixing_ratio_from_rh(r_v, self.rh_bg1[None, None, :])
        # Column vapour in kg m^-2 (no unit-conversion constant needed).
        column_vapour = np.mean(np.sum(self.w_v, axis=2) * self.dz)
        return {
            "moisture_enabled": True,
            "surface_mixing_ratio_g_kg": float(np.mean(r_v[:, :, 0]) * 1000.0),
            "mixing_ratio_min_g_kg": float(np.min(r_v) * 1000.0),
            "mixing_ratio_max_g_kg": float(np.max(r_v) * 1000.0),
            "column_water_vapour_kg_m2": float(column_vapour),
            "relative_humidity_surface_percent": float(np.mean(
                100.0 * r_v[:, :, 0] / self.r_vs_bg1[0])),
            "saturation_ratio_max": float(np.max(r_v / r_vs)),
            "virtual_temperature_surface_k": float(np.mean(self.T_bg[0])),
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
        if self.moisture_enabled and self.w_v is not None:
            payload["mixing_ratio_vapour_kg_kg"] = self.w_v / rho
            payload["relative_humidity_percent"] = 100.0 * (self.w_v / rho) / self.r_vs_bg1[None, None, :]
        np.savez_compressed(path, **payload)
        return path

    def export_dict(self):
        payload = super().export_dict()
        if self.moisture_enabled:
            payload.setdefault("limitations", []).append(
                "moisture enters only through the observed vapour tracer and the virtual-temperature "
                "background (T_v = T theta_v / theta from committed columns); the repository contains no "
                "saturation-vapour-pressure, latent-heat or rain-drop formula, so condensation, latent "
                "heating and precipitation are not computed")
        return payload
