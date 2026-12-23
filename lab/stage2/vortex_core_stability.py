"""Stage 11 — vortex-core stability laboratory (Stage-2 section 2.8).

Integrated verbatim from the owner's `tornado-lab-stage11-vortex-core-stability`
package (7 tests). Explicitly reduced-order: the modal closure below is a
declared experiment harness, not a Navier-Stokes eigenvalue solver.

Original module header:

Stage 11: reproducible, explicitly reduced-order vortex-core stability lab.

This module does NOT solve the full 3-D Navier–Stokes equations and does not
derive a physical force law for needles/rings/helical ties. It separates:
(1) analytic base-vortex diagnostics, (2) Fourier geometry of core-shape modes,
(3) a transparent phenomenological modal experiment for sensitivity analysis.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
import math
from typing import Dict, Iterable
import numpy as np

@dataclass(frozen=True)
class VortexProfile:
    name: str
    core_radius: float = 1.0
    peak_speed: float = 1.0

    def velocity(self, r):
        r = np.asarray(r, dtype=float)
        if np.any(r < 0): raise ValueError("r must be non-negative")
        R, V = self.core_radius, self.peak_speed
        if self.name == "rankine":
            return np.where(r <= R, V*r/R, V*R/np.maximum(r, 1e-300))
        if self.name == "lamb_oseen":
            # Gamma chosen so V_theta(R) = peak_speed.
            # V_theta = Gamma/(2 pi r) * (1-exp(-r^2/a^2))
            # a selected so the profile's characteristic scale is R.
            x = np.maximum(r/R, 1e-12)
            c = 1.0 - math.exp(-1.0)
            return np.where(r == 0, 0.0, V*(1.0-np.exp(-x*x))/(c*np.maximum(x,1e-300)))
        raise ValueError("profile name must be rankine or lamb_oseen")

    def angular_velocity(self, r):
        r = np.asarray(r, dtype=float)
        v = self.velocity(r)
        return np.divide(v, r, out=np.full_like(v, self.peak_speed/self.core_radius), where=r>0)

    def axial_vorticity(self, r):
        r = np.asarray(r, dtype=float)
        # ζ = (1/r) d(r Vθ)/dr; analytic for both profiles.
        R, V = self.core_radius, self.peak_speed
        if self.name == "rankine":
            return np.where(r < R, 2*V/R, 0.0)
        if self.name == "lamb_oseen":
            x = r/R
            c = 1.0 - math.exp(-1.0)
            return (2*V/(R*c)) * np.exp(-x*x)
        raise ValueError("unknown profile")

    def rayleigh_discriminant(self, r):
        """Phi=2*Omega*zeta; Phi<0 is the local centrifugal-instability sign."""
        return 2.0*self.angular_velocity(r)*self.axial_vorticity(r)


def core_boundary(theta, z, radius, modes):
    """R(theta,z)=R0+sum[A_m cos(m theta+kz)+B_m sin(...)]."""
    th, zz = np.broadcast_arrays(np.asarray(theta,float), np.asarray(z,float))
    out = np.full(th.shape, float(radius))
    for m, k, a, b in modes:
        phase = m*th + k*zz
        out += a*np.cos(phase) + b*np.sin(phase)
    return out


def mode_amplitude(theta, z, radius_field, m, k):
    """Complex Fourier coefficient; normalized so a*cos(...) gives |a|/2."""
    th, zz, rr = np.broadcast_arrays(np.asarray(theta,float), np.asarray(z,float),
                                     np.asarray(radius_field,float))
    q = rr - np.mean(rr)
    return np.mean(q*np.exp(-1j*(m*th+k*zz)))


@dataclass(frozen=True)
class ModalParameters:
    """All rates are nondimensional. Structure coefficients are hypotheses."""
    viscosity: float = 0.02
    axial_wavenumber: float = 1.0
    base_growth: float = 0.0
    needle_damping: float = 0.0
    ring_damping: float = 0.0
    helix_damping: float = 0.0
    azimuthal_fastener_damping: float = 0.0
    # Cross-couplings can destabilize other modes; zero is the neutral baseline.
    ring_to_m2: float = 0.0
    helix_to_m1: float = 0.0

    def validate(self):
        for key, value in asdict(self).items():
            if not np.isfinite(value): raise ValueError(f"{key} must be finite")
        if self.viscosity < 0: raise ValueError("viscosity must be >= 0")
        if self.axial_wavenumber < 0: raise ValueError("k must be >= 0")


def modal_growth_rates(modes: Iterable[int], p: ModalParameters) -> Dict[int,float]:
    """Declared reduced-order closure, NOT a Navier–Stokes eigenvalue solver.

    sigma_m = g0 - nu(k²+m²) - d_m + cross_m.
    The m-dependence of damping is an experiment parameterization, not derived
    from a physical needle/ring/fastener model.
    """
    p.validate()
    result = {}
    for m in modes:
        if int(m) != m or m < 0: raise ValueError("modes must be nonnegative integers")
        damping = (p.needle_damping if m == 1 else 0.0)
        damping += p.ring_damping if m == 0 else 0.0
        damping += p.helix_damping if m == 1 else 0.0
        damping += p.azimuthal_fastener_damping if m >= 2 else 0.0
        cross = p.ring_to_m2 if m == 2 else 0.0
        cross += p.helix_to_m1 if m == 1 else 0.0
        result[int(m)] = p.base_growth - p.viscosity*(p.axial_wavenumber**2 + m*m) - damping + cross
    return result


def evolve_modes(initial: Dict[int,complex], rates: Dict[int,float], times):
    """Exact integration of the constant-coefficient linear modal ODE."""
    t = np.asarray(times,float)
    if t.ndim != 1 or len(t)==0 or np.any(np.diff(t)<0):
        raise ValueError("times must be a nonempty nondecreasing 1-D array")
    out = {}
    for m, a0 in initial.items():
        if m not in rates: raise KeyError(f"missing growth rate for m={m}")
        out[int(m)] = np.asarray(a0,dtype=complex)*np.exp(rates[m]*t)
    return out


def classify_modes(rates: Dict[int,float], tol=1e-12):
    return {m: ("growing" if s>tol else "decaying" if s < -tol else "neutral")
            for m,s in rates.items()}


def rayleigh_profile_report(profile: VortexProfile, r):
    r=np.asarray(r,float)
    phi=profile.rayleigh_discriminant(r)
    return {
        "profile": profile.name,
        "min_rayleigh_discriminant": float(np.min(phi)),
        "negative_fraction": float(np.mean(phi < -1e-12)),
        "axisymmetric_sign_test": "centrifugal-sign-risk" if np.any(phi < -1e-12) else "no-negative-region-detected",
        "warning": "A local sign diagnostic is not a complete stability proof."
    }


def run_experiment():
    radii=np.linspace(0.0,5.0,501)
    profiles={}
    for name in ("rankine","lamb_oseen"):
        profiles[name]=rayleigh_profile_report(VortexProfile(name),radii)
    modes=[0,1,2,3,4,5]
    scenarios={
      "control": ModalParameters(base_growth=0.16, viscosity=0.012),
      "needles_only": ModalParameters(base_growth=0.16, viscosity=0.012, needle_damping=0.12),
      "needles_rings": ModalParameters(base_growth=0.16, viscosity=0.012, needle_damping=0.12, ring_damping=0.08, ring_to_m2=0.03),
      "needles_rings_helix": ModalParameters(base_growth=0.16, viscosity=0.012, needle_damping=0.12, ring_damping=0.08, helix_damping=0.05, ring_to_m2=0.03, helix_to_m1=0.02),
      "all_hypothetical_structures": ModalParameters(base_growth=0.16, viscosity=0.012, needle_damping=0.12, ring_damping=0.08, helix_damping=0.05, azimuthal_fastener_damping=0.06, ring_to_m2=0.03, helix_to_m1=0.02)
    }
    table={}
    for name,p in scenarios.items():
        rates=modal_growth_rates(modes,p)
        table[name]={"parameters":asdict(p),"growth_rates":{str(k):v for k,v in rates.items()},
                     "classification":{str(k):v for k,v in classify_modes(rates).items()},
                     "max_growth_rate":max(rates.values())}
    return {"scope":"reduced-order sensitivity experiment; not DNS or measured tornado physics",
            "modes":modes,"profiles":profiles,"scenarios":table,
            "interpretation":"Intervention coefficients are user-set hypothetical closures. Their effect demonstrates the consequences of the assumed ODE only."}
