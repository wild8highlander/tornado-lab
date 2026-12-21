"""Stage 4: finite-volume compressible atmospheric-domain prototype (SI units).

This module is intentionally separate from compressible.py.  The latter is a
periodic pseudo-spectral model.  This module uses a Cartesian finite-volume shear-aware Rusanov flux, optional
linearized characteristic or periodic horizontal boundaries, and impermeable
no-slip wall conditions. A moving upper wall is available for canonical
Couette validation. The archive's Phi-Gyre/Boussinesq velocity seed is
interpolated and tapered into the open atmospheric domain.

The default atmosphere is an explicitly ASSUMED isothermal hydrostatic
reference state, not an observed sounding or tornado dataset.  The model is a
research prototype: low-order spatial fluxes, simple boundary treatment, and
no empirical calibration.  LES uses a simple Smagorinsky eddy-viscosity
addition; DNS means no SGS term, not fully resolved turbulence.
"""
from __future__ import annotations
import json, math
from pathlib import Path
from typing import Any, Dict, Optional
import numpy as np
from boussinesq import BoussinesqTornadoSimulation

DEFAULT_ATMOSPHERE: Dict[str, Any] = {
    "nx": 48, "ny": 48, "nz": 48,
    "lx_m": 6000.0, "ly_m": 6000.0, "lz_m": 3000.0,
    "p_surface_pa": 101325.0, "temperature_k": 288.15,
    "gas_constant_j_kg_k": 287.05, "gamma": 1.4,
    "gravity_m_s2": 9.80665,
    "velocity_scale_ms": 25.0,
    "dynamic_viscosity_pa_s": 1.81e-5,
    "prandtl": 0.71, "les_enabled": False, "smagorinsky_cs": 0.12,
    "turbulent_prandtl": 0.7,
    "radial_inflow": 0.04, "updraft": 0.12,
    "circulation_scale": 0.035, "tornado_seed": 1.0, "seed": 424242,
    "cfl_target": 0.30, "characteristic_boundaries": True,
    "top_boundary": "characteristic", "top_wall_velocity_ms": 0.0, "periodic_horizontal": False,
}


def _interp_periodic_axis(a: np.ndarray, target: np.ndarray, axis: int) -> np.ndarray:
    """Periodic linear interpolation from source index coordinates [0,n)."""
    n = a.shape[axis]
    q = np.mod(target, float(n))
    lo = np.floor(q).astype(int); hi = (lo + 1) % n
    w = q - lo
    aa = np.take(a, lo, axis=axis)
    bb = np.take(a, hi, axis=axis)
    shape = [1] * a.ndim; shape[axis] = len(target)
    return aa * (1.0 - w.reshape(shape)) + bb * w.reshape(shape)


class AtmosphericFiniteVolume:
    """3-D compressible ideal-gas finite-volume prototype in SI units."""
    def __init__(self, config: Optional[Dict[str, Any]] = None):
        self.config = dict(DEFAULT_ATMOSPHERE)
        if config: self.config.update(config)
        c = self.config
        for key in ("nx", "ny", "nz"):
            c[key] = int(c[key])
            if c[key] < 8: raise ValueError(f"{key} must be >= 8")
        for key in ("lx_m", "ly_m", "lz_m", "p_surface_pa", "temperature_k", "gas_constant_j_kg_k", "gamma", "gravity_m_s2", "velocity_scale_ms", "dynamic_viscosity_pa_s", "prandtl", "cfl_target"):
            c[key] = float(c[key])
        if min(c[k] for k in ("lx_m", "ly_m", "lz_m", "p_surface_pa", "temperature_k", "gas_constant_j_kg_k", "velocity_scale_ms", "dynamic_viscosity_pa_s", "prandtl")) <= 0:
            raise ValueError("physical scales and transport properties must be positive")
        if c["gamma"] <= 1 or not 0 < c["cfl_target"] <= 0.5: raise ValueError("gamma must exceed 1 and CFL target must be in (0, 0.5]")
        if c.get("top_boundary") not in ("characteristic", "moving_wall"):
            raise ValueError("top_boundary must be characteristic or moving_wall")
        c["top_wall_velocity_ms"] = float(c.get("top_wall_velocity_ms", 0.0))
        self.dx = c["lx_m"] / c["nx"]; self.dy = c["ly_m"] / c["ny"]; self.dz = c["lz_m"] / c["nz"]
        self.spacing = (self.dx, self.dy, self.dz)
        self.x = (np.arange(c["nx"]) + 0.5) * self.dx - 0.5*c["lx_m"]
        self.y = (np.arange(c["ny"]) + 0.5) * self.dy - 0.5*c["ly_m"]
        self.z = (np.arange(c["nz"]) + 0.5) * self.dz
        self.X, self.Y, self.Z = np.meshgrid(self.x, self.y, self.z, indexing="ij")
        self.time = 0.0; self.history = []
        self.R = c["gas_constant_j_kg_k"]; self.gamma = c["gamma"]
        self.cv = self.R / (self.gamma - 1.0); self.cp = self.gamma*self.cv
        # Isothermal hydrostatic reference atmosphere: dp/dz = -rho*g.
        self.p_bg = c["p_surface_pa"] * np.exp(-c["gravity_m_s2"]*self.z/(self.R*c["temperature_k"]))
        self.rho_bg = self.p_bg/(self.R*c["temperature_k"])
        self.p_bg3 = np.broadcast_to(self.p_bg[None,None,:], (c["nx"],c["ny"],c["nz"]))
        self.rho_bg3 = np.broadcast_to(self.rho_bg[None,None,:], self.p_bg3.shape)
        self.q_ambient = self._conservative(self.rho_bg3, np.zeros((3,*self.rho_bg3.shape)), self.p_bg3)
        # Discrete well-balanced correction: compensate the finite-volume
        # pressure-gradient truncation error for the chosen hydrostatic base.
        self._hydrostatic_correction = self._background_pressure_divergence() + self.rho_bg3*c["gravity_m_s2"]
        self.q = self._initial_state()
        self.history.append(self.diagnostics())

    def _conservative(self, rho, u, p):
        q = np.empty((5,*rho.shape), dtype=np.float64)
        q[0] = rho; q[1:4] = rho[None,...]*u
        q[4] = p/(self.gamma-1.0) + 0.5*rho*np.sum(u*u, axis=0)
        return q

    def _initial_state(self):
        c = self.config
        # Reuse archive's existing Phi-Gyre/Boussinesq seed at its maximum
        # supported resolution, then periodically interpolate to target grid.
        seed_n = 32
        seed_cfg = {"grid":seed_n, "steps":0, "radial_inflow":c["radial_inflow"], "updraft":c["updraft"], "circulation_scale":c["circulation_scale"], "tornado_seed":c["tornado_seed"], "seed":c["seed"]}
        seed_sim = BoussinesqTornadoSimulation(seed_cfg)
        u0 = seed_sim.grid.velocity(seed_sim.u_hat) * c["velocity_scale_ms"]
        # Map x,y across [0,2pi); shift z by pi so the archive's central
        # vertical seed maps to the lower part of the physical domain.
        tx = np.arange(c["nx"])*seed_n/c["nx"]
        ty = np.arange(c["ny"])*seed_n/c["ny"]
        tz = (np.arange(c["nz"])+0.5)*seed_n/c["nz"] + seed_n/2.0
        u = u0
        u = _interp_periodic_axis(u, tx, 1)
        u = _interp_periodic_axis(u, ty, 2)
        u = _interp_periodic_axis(u, tz, 3)
        # Smoothly taper the periodic seed to ambient boundaries; this is an
        # explicit embedding choice, not a derived atmospheric inflow profile.
        wx = np.sin(np.pi*(np.arange(c["nx"])+0.5)/c["nx"])**0.5
        wy = np.sin(np.pi*(np.arange(c["ny"])+0.5)/c["ny"])**0.5
        wz = np.sin(np.pi*(np.arange(c["nz"])+0.5)/c["nz"])**0.5
        taper = wx[:,None,None]*wy[None,:,None]*wz[None,None,:]
        u *= taper[None,...]
        rho = np.array(self.rho_bg3, copy=True)
        p = np.array(self.p_bg3, copy=True)
        return self._conservative(rho,u,p)

    def primitive(self, q=None):
        q = self.q if q is None else q
        rho=q[0]
        if np.min(rho) <= 0 or not np.all(np.isfinite(q)): raise FloatingPointError("non-positive density or non-finite conservative state")
        u=q[1:4]/rho[None,...]
        kinetic=0.5*rho*np.sum(u*u,axis=0)
        internal=q[4]-kinetic
        p=(self.gamma-1.0)*internal
        T=p/(rho*self.R)
        if np.min(p)<=0 or np.min(T)<=0: raise FloatingPointError("non-positive pressure or temperature")
        return rho,u,p,T

    def _characteristic_ghost(self, q_face, axis, side):
        """Linearized Euler characteristic outflow ghost around ambient state.

        The incoming acoustic characteristic is set to its ambient value (zero
        perturbation); the outgoing characteristic is extrapolated from the
        adjacent cell. Entropy and tangential velocity perturbations are copied.
        This is a linearized characteristic boundary, not a fully nonlinear
        NSCBC treatment.
        """
        amb = np.take(self.q_ambient, 0 if side == "low" else -1, axis=axis+1)
        rho, u, pressure, _ = self.primitive(q_face)
        rho0, u0, p0, _ = self.primitive(amb)
        sign = -1.0 if side == "low" else 1.0
        c0 = np.sqrt(self.gamma*p0/rho0)
        dp = pressure-p0
        vn_out = sign*u[axis]
        outgoing = vn_out + dp/(rho0*c0)
        vn_ghost = 0.5*outgoing
        dp_ghost = 0.5*rho0*c0*outgoing
        rho_ghost = rho0 + dp_ghost/(c0*c0)
        u_ghost = np.array(u, copy=True)
        u_ghost[axis] = sign*vn_ghost
        p_ghost = p0 + dp_ghost
        if np.any(rho_ghost <= 0) or np.any(p_ghost <= 0):
            # Robust fallback for a strongly nonlinear boundary excursion.
            return np.array(amb, copy=True)
        return self._conservative(rho_ghost, u_ghost, p_ghost)

    def _wall_ghost(self, q_face, wall_velocity=(0.0, 0.0, 0.0)):
        """Mirror primitive velocity about a no-penetration moving wall."""
        rho, u, pressure, _ = self.primitive(q_face)
        uw = np.asarray(wall_velocity, dtype=float).reshape(3, *([1] * rho.ndim))
        ug = 2.0 * uw - u
        # Reflect only the wall-normal component about zero wall-normal speed.
        ug[2] = -u[2]
        return self._conservative(rho, ug, pressure)

    def _pad_axis(self, q, axis):
        pad_width=[(0,0)]*q.ndim; pad_width[axis+1]=(1,1)
        qp=np.pad(q,pad_width,mode="edge")
        sl=[slice(None)]*q.ndim; sl[axis+1]=0
        sr=[slice(None)]*q.ndim; sr[axis+1]=-1
        if axis == 2:
            qp[tuple(sl)] = self._wall_ghost(np.take(q,0,axis=3))
            if self.config.get("top_boundary") == "moving_wall":
                qp[tuple(sr)] = self._wall_ghost(np.take(q,-1,axis=3),
                    (self.config["top_wall_velocity_ms"], 0.0, 0.0))
            elif self.config.get("characteristic_boundaries", True):
                qp[tuple(sr)] = self._characteristic_ghost(np.take(q,-1,axis=3),axis,"high")
            else:
                qp[tuple(sr)] = np.take(self.q_ambient,-1,axis=3)
        else:
            if self.config.get("periodic_horizontal", False):
                qp[tuple(sl)] = np.take(q,-1,axis=axis+1)
                qp[tuple(sr)] = np.take(q,0,axis=axis+1)
            elif self.config.get("characteristic_boundaries", True):
                qp[tuple(sl)] = self._characteristic_ghost(np.take(q,0,axis=axis+1),axis,"low")
                qp[tuple(sr)] = self._characteristic_ghost(np.take(q,-1,axis=axis+1),axis,"high")
            else:
                qp[tuple(sl)] = np.take(self.q_ambient,0,axis=axis+1)
                qp[tuple(sr)] = np.take(self.q_ambient,-1,axis=axis+1)
        return qp

    def _euler_face_flux(self, ql, qr, axis, qbl, qbr):
        rl,ul,pl,_=self.primitive(ql); rr,ur,pr,_=self.primitive(qr)
        unl=ul[axis]; unr=ur[axis]
        fl=np.empty_like(ql); fr=np.empty_like(qr)
        fl[0]=rl*unl; fr[0]=rr*unr
        for i in range(3):
            fl[i+1]=rl*ul[i]*unl + (pl if i==axis else 0.0)
            fr[i+1]=rr*ur[i]*unr + (pr if i==axis else 0.0)
        fl[4]=(ql[4]+pl)*unl; fr[4]=(qr[4]+pr)*unr
        cl=np.sqrt(self.gamma*pl/rl); cr=np.sqrt(self.gamma*pr/rr)
        a=np.maximum(np.abs(unl)+cl,np.abs(unr)+cr)
        # Rusanov diffusion acts on perturbations relative to the hydrostatic
        # reference, so the resting stratified atmosphere is an exact discrete
        # equilibrium rather than being spuriously diffused by density jumps.
        jump=(qr-ql)-(qbr-qbl)
        # A scalar Rusanov speed applied to every conserved component creates
        # O(c*dx) artificial viscosity in contact/shear waves. Preserve the
        # linearly-degenerate tangential momentum waves and diffuse the
        # thermodynamic/normal-acoustic jump instead. This is a shear-aware
        # low-order flux, not a full HLLC/Roe characteristic solver.
        for i in range(3):
            if i != axis:
                jump[i+1] = 0.0
        rbl,ubl,pbl,_=self.primitive(qbl); rbr,ubr,pbr,_=self.primitive(qbr)
        jump[4] = ((pr-pl)-(pbr-pbl))/(self.gamma-1.0) + 0.5*(rr*unr*unr-rl*unl*unl-rbr*ubr[axis]*ubr[axis]+rbl*ubl[axis]*ubl[axis])
        return 0.5*(fl+fr)-0.5*a[None,...]*jump

    def _background_pressure_divergence(self):
        q=self.q_ambient
        qp=self._pad_axis(q,2)
        left=np.take(qp,range(qp.shape[3]-1),axis=3)
        right=np.take(qp,range(1,qp.shape[3]),axis=3)
        _,_,pl,_=self.primitive(left); _,_,pr,_=self.primitive(right)
        pf=0.5*(pl+pr)
        lo=np.take(pf,range(pf.shape[2]-1),axis=2)
        hi=np.take(pf,range(1,pf.shape[2]),axis=2)
        return (hi-lo)/self.dz

    def _gradients(self,u,T):
        grads=np.empty((3,3,*T.shape),dtype=np.float64)
        for i in range(3):
            for j,h in enumerate(self.spacing): grads[i,j]=np.gradient(u[i],h,axis=j,edge_order=2)
        gradT=np.stack([np.gradient(T,h,axis=j,edge_order=2) for j,h in enumerate(self.spacing)])
        return grads,gradT

    def rhs(self,q):
        rho,u,p,T=self.primitive(q); c=self.config
        rhs=np.zeros_like(q)
        # Conservative inviscid Rusanov face fluxes.
        for axis,h in enumerate(self.spacing):
            qp=self._pad_axis(q,axis)
            left=np.take(qp,range(qp.shape[axis+1]-1),axis=axis+1)
            right=np.take(qp,range(1,qp.shape[axis+1]),axis=axis+1)
            qbp=self._pad_axis(self.q_ambient,axis)
            qbl=np.take(qbp,range(qbp.shape[axis+1]-1),axis=axis+1)
            qbr=np.take(qbp,range(1,qbp.shape[axis+1]),axis=axis+1)
            face=self._euler_face_flux(left,right,axis,qbl,qbr)
            if axis == 2:
                # Impermeable wall: the inviscid wall flux has zero mass,
                # tangential-momentum and energy transport. Rusanov's generic
                # jump dissipation must not act as an artificial wall shear.
                face[:,:, :,0] = 0.0
                face[3,:,:,0] = self.primitive(np.take(q,0,axis=3))[2]
                face[:,:,:, -1] = 0.0
                face[3,:,:, -1] = self.primitive(np.take(q,-1,axis=3))[2]
            # Face divergence on cell centers.
            lo=np.take(face,range(face.shape[axis+1]-1),axis=axis+1)
            hi=np.take(face,range(1,face.shape[axis+1]),axis=axis+1)
            rhs -= (hi-lo)/h
        # Molecular viscous stress and Fourier heat conduction.  LES adds a
        # local Smagorinsky eddy viscosity to the same stress/heat flux.
        grad,gradT=self._gradients(u,T)
        div=grad[0,0]+grad[1,1]+grad[2,2]
        S=0.5*(grad+np.swapaxes(grad,0,1))
        for i in range(3): S[i,i]-=div/3.0
        mu=np.full_like(rho,c["dynamic_viscosity_pa_s"])
        if c["les_enabled"]:
            delta=(self.dx*self.dy*self.dz)**(1/3)
            strain=np.sqrt(np.maximum(2*np.sum(S*S,axis=(0,1)),0.0))
            mu += rho*(c["smagorinsky_cs"]*delta)**2*strain
        tau=2.0*mu[None,None,...]*S
        kappa=mu*self.cp/c["prandtl"]
        # Add divergence of viscous stress and heat flux using centered
        # cell-to-face interpolation. Boundary gradients use edge stencils.
        for axis,h in enumerate(self.spacing):
            viscous_work_face = None
            for i in range(3):
                face_tau=0.5*(np.take(tau[i,axis],range(tau.shape[2+axis]-1),axis=axis)+np.take(tau[i,axis],range(1,tau.shape[2+axis]),axis=axis))
                face_u=0.5*(np.take(u[i],range(u.shape[1+axis]-1),axis=axis)+np.take(u[i],range(1,u.shape[1+axis]),axis=axis))
                term=face_u*face_tau
                viscous_work_face = term if viscous_work_face is None else viscous_work_face+term
                # Pad edge face values to recover n cell divergences.
                pad=np.pad(face_tau,[(1,1) if j==axis else (0,0) for j in range(3)],mode="edge")
                if axis == 2:
                    # Explicit wall-face shear on both horizontal walls.
                    if i in (0, 1):
                        wall_shear = 2.0*mu[:,:,0]*u[i,:,:,0]/self.dz
                        pad[:,:,0] = wall_shear
                        if c.get("top_boundary") == "moving_wall":
                            top_shear = 2.0*mu[:,:,-1]*(c["top_wall_velocity_ms"]-u[i,:,:,-1])/self.dz if i == 0 else -2.0*mu[:,:,-1]*u[i,:,:,-1]/self.dz
                            pad[:,:,-1] = top_shear
                    else:
                        pad[:,:,0] = 0.0
                        if c.get("top_boundary") == "moving_wall": pad[:,:,-1] = 0.0
                rhs[i+1] += (np.take(pad,range(1,pad.shape[axis]),axis=axis)-np.take(pad,range(0,pad.shape[axis]-1),axis=axis))/h
            # Conservative viscous work flux u dot tau. At impermeable walls,
            # mechanical power is wall velocity dotted with wall traction.
            work_pad=np.pad(viscous_work_face,[(1,1) if j==axis else (0,0) for j in range(3)],mode="edge")
            if axis == 2:
                work_pad[:,:,0] = 0.0
                if c.get("top_boundary") == "moving_wall":
                    top_shear_x=2.0*mu[:,:,-1]*(c["top_wall_velocity_ms"]-u[0,:,:,-1])/self.dz
                    work_pad[:,:,-1]=c["top_wall_velocity_ms"]*top_shear_x
            rhs[4] += (np.take(work_pad,range(1,work_pad.shape[axis]),axis=axis)-np.take(work_pad,range(0,work_pad.shape[axis]-1),axis=axis))/h
            heat=-kappa*gradT[axis]
            face_heat=0.5*(np.take(heat,range(heat.shape[axis]-1),axis=axis)+np.take(heat,range(1,heat.shape[axis]),axis=axis))
            pad=np.pad(face_heat,[(1,1) if j==axis else (0,0) for j in range(3)],mode="edge")
            if axis == 2:
                # Adiabatic impermeable walls have zero conductive heat flux.
                pad[:,:,0] = 0.0
                if c.get("top_boundary") == "moving_wall": pad[:,:,-1] = 0.0
            # heat is q=-k grad(T), so the conservative energy source is -div(q).
            rhs[4] -= (np.take(pad,range(1,pad.shape[axis]),axis=axis)-np.take(pad,range(0,pad.shape[axis]-1),axis=axis))/h
        # Gravity acts on total density; hydrostatic reference is included in
        # the initial state. Energy source is rho*g*w.
        g=c["gravity_m_s2"]
        gravity_force = -rho*g + self._hydrostatic_correction
        rhs[3] += gravity_force
        rhs[4] += gravity_force*u[2]
        return rhs

    def stable_dt(self):
        rho,u,p,T=self.primitive()
        sound=np.sqrt(self.gamma*p/rho)
        rates=(np.max(np.abs(u[0])+sound)/self.dx + np.max(np.abs(u[1])+sound)/self.dy + np.max(np.abs(u[2])+sound)/self.dz)
        dt=self.config["cfl_target"]/max(rates,1e-30)
        # Explicit viscous stability estimate in 3D.
        mu_max=self.config["dynamic_viscosity_pa_s"]
        if self.config["les_enabled"]:
            grad,_=self._gradients(u,T)
            div=grad[0,0]+grad[1,1]+grad[2,2]
            S=0.5*(grad+np.swapaxes(grad,0,1))
            for i in range(3): S[i,i]-=div/3.0
            strain=np.sqrt(np.maximum(2*np.sum(S*S,axis=(0,1)),0.0))
            delta=(self.dx*self.dy*self.dz)**(1/3)
            mu_max += float(np.max(rho*(self.config["smagorinsky_cs"]*delta)**2*strain))
        nu=mu_max/np.min(rho)
        alpha=nu/self.config["prandtl"]
        diffusivity=max(nu,alpha)
        dt_visc=0.20/(2.0*diffusivity*(1/self.dx**2+1/self.dy**2+1/self.dz**2))
        return min(dt,dt_visc)

    def step_once(self,dt=None):
        dt=self.stable_dt() if dt is None else float(dt)
        if dt<=0: raise ValueError("dt must be positive")
        q0=self.q
        k1=self.rhs(q0)
        q1=q0+dt*k1
        self.primitive(q1)
        k2=self.rhs(q1)
        qn=0.5*(q0+q1+dt*k2)
        self.primitive(qn)
        self.q=qn; self.time+=dt
        d=self.diagnostics(); d["dt_s"]=dt; d["cfl_estimate"]=self.cfl_number(dt)
        self.history.append(d); return d

    def cfl_number(self,dt):
        rho,u,p,T=self.primitive(); a=np.sqrt(self.gamma*p/rho)
        return float(dt*(np.max(np.abs(u[0])+a)/self.dx+np.max(np.abs(u[1])+a)/self.dy+np.max(np.abs(u[2])+a)/self.dz))

    def diagnostics(self):
        rho,u,p,T=self.primitive()
        mass=float(np.sum(rho)*self.dx*self.dy*self.dz)
        kinetic=float(0.5*np.mean(rho*np.sum(u*u,axis=0)))
        total=float(np.mean(self.q[4]))
        div=sum(np.gradient(u[i],self.spacing[i],axis=i,edge_order=2) for i in range(3))
        # Vorticity in SI s^-1.
        ux_y=np.gradient(u[0],self.dy,axis=1,edge_order=2); ux_z=np.gradient(u[0],self.dz,axis=2,edge_order=2)
        uy_x=np.gradient(u[1],self.dx,axis=0,edge_order=2); uy_z=np.gradient(u[1],self.dz,axis=2,edge_order=2)
        uz_x=np.gradient(u[2],self.dx,axis=0,edge_order=2); uz_y=np.gradient(u[2],self.dy,axis=1,edge_order=2)
        vort=np.stack((uz_y-uy_z,ux_z-uz_x,uy_x-ux_y))
        vmag=np.sqrt(np.sum(vort*vort,axis=0))
        # Cylindrical radial velocity about the horizontal domain centre. A
        # negative mean is an emergent inward flux diagnostic, not a forcing.
        rr=np.sqrt(self.X*self.X+self.Y*self.Y)
        ur=np.zeros_like(rr)
        mask=rr>0
        ur[mask]=(u[0][mask]*self.X[mask]+u[1][mask]*self.Y[mask])/rr[mask]
        # Vertical-vorticity stretching term and w-T covariance are diagnostic
        # correlations; neither is an independent source term in the solver.
        gradw_x=np.gradient(u[2],self.dx,axis=0,edge_order=2)
        gradw_y=np.gradient(u[2],self.dy,axis=1,edge_order=2)
        gradw_z=np.gradient(u[2],self.dz,axis=2,edge_order=2)
        stretch_z=vort[0]*gradw_x+vort[1]*gradw_y+vort[2]*gradw_z
        tanom=T-self.config["temperature_k"]
        wt_cov=float(np.mean((u[2]-np.mean(u[2]))*(tanom-np.mean(tanom))))
        return {"time_s":float(self.time),"mass_kg":mass,"mass_mean_density_kg_m3":float(np.mean(rho)),"rho_min_kg_m3":float(np.min(rho)),"rho_max_kg_m3":float(np.max(rho)),"pressure_min_pa":float(np.min(p)),"pressure_max_pa":float(np.max(p)),"temperature_min_k":float(np.min(T)),"temperature_max_k":float(np.max(T)),"speed_max_ms":float(np.max(np.sqrt(np.sum(u*u,axis=0)))),"vorticity_max_s1":float(np.max(vmag)),"enstrophy_s2":float(0.5*np.mean(vmag*vmag)),"vertical_vorticity_rms_s1":float(np.sqrt(np.mean(vort[2]*vort[2]))),"vertical_vorticity_stretching_mean_s2":float(np.mean(stretch_z)),"radial_velocity_mean_ms":float(np.mean(ur)),"radial_velocity_min_ms":float(np.min(ur)),"vertical_velocity_temperature_covariance_k_ms":wt_cov,"temperature_anomaly_rms_k":float(np.sqrt(np.mean(tanom*tanom))),"divergence_rms_s1":float(np.sqrt(np.mean(div*div))),"kinetic_energy_density_j_m3":kinetic,"total_energy_density_j_m3":total,"les_enabled":bool(self.config["les_enabled"])}

    def export_fields(self,path):
        path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
        rho,u,p,T=self.primitive()
        np.savez_compressed(path,x=self.x,y=self.y,z=self.z,rho=rho,u=u[0],v=u[1],w=u[2],pressure=p,temperature=T,time_s=np.asarray(self.time),config_json=np.asarray(json.dumps(self.config,sort_keys=True)),units=np.asarray("SI: m, s, kg, K, Pa"))
        return path

    def export_dict(self):
        return {"model":"3-D compressible ideal-gas finite-volume prototype in SI units","config":dict(self.config),"history":self.history,"boundary_conditions":{"bottom":"impermeable no-slip wall with explicit wall-face shear and adiabatic heat flux","lateral":"linearized Euler characteristic outflow; incoming acoustic characteristic set to ambient (optional fixed-reservoir fallback)","top":"moving no-slip wall when top_boundary=moving_wall; otherwise linearized Euler characteristic outflow"},"background":"isothermal hydrostatic ideal-gas atmosphere; assumed reference state, not observed sounding","initialization":"archive Phi-Gyre/Boussinesq velocity seed, interpolated from 32^3 and tapered to domain boundaries","limitations":["low-order shear-aware Rusanov inviscid flux; not a full HLLC/Roe solver or production atmospheric CFD","linearized characteristic open boundaries reduce incoming acoustic content but are not fully nonlinear NSCBC and require reflection-coefficient validation","hydrostatic balance is not exactly well-balanced at finite resolution","no terrain, Coriolis, moisture, phase changes, radiation, or empirical observations","DNS label means no SGS closure; resolution is not shown to resolve all turbulence","not an empirically calibrated or validated tornado reconstruction"]}


def run_resolution_study(grids=(48,64),steps=1,config=None):
    results=[]
    for n in grids:
        cfg=dict(config or {}); cfg.update(nx=n,ny=n,nz=n)
        sim=AtmosphericFiniteVolume(cfg)
        init=sim.diagnostics(); dt=sim.stable_dt()
        for _ in range(int(steps)): sim.step_once(dt)
        results.append({"grid":n,"spacing_m":list(sim.spacing),"stable_dt_s":dt,"initial":init,"final":sim.diagnostics(),"cfl":sim.cfl_number(dt)})
    return {"study":"SI grid-resolution sensitivity, short run; not a convergence proof","results":results}
