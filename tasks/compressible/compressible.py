"""Conservative variable-density, ideal-gas compressible extension.

Dimensionless periodic-box research model. Reuses the archive's SpectralGrid
and Phi-Gyre/Boussinesq initial velocity. It is NOT an open-boundary or
empirically calibrated atmospheric tornado model. Periodic stratification is
an idealized perturbation, not a hydrostatic atmospheric sounding.

Conserved state: q=(rho, rho*u_x, rho*u_y, rho*u_z, rho*E).
Ideal gas: p=(gamma-1)*(rho*E - |rho*u|^2/(2*rho)); T=p/(rho*R).
Viscous stress and heat conduction are included; optional Smagorinsky SGS
terms provide an LES comparison branch.
"""
from __future__ import annotations
import json, math
from pathlib import Path
from typing import Any, Dict, Optional
import numpy as np
# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))
from solver import SpectralGrid
from boussinesq import BoussinesqTornadoSimulation

DEFAULT_COMPRESSIBLE_CONFIG: Dict[str, Any] = {
    "grid": 16, "dt": 2.0e-4, "steps": 50,
    "gamma": 1.4, "gas_constant": 1.0, "cv": 2.5,
    "reynolds": 400.0, "prandtl": 0.71,
    "gravity_z": -0.1, "rho_stratification": 0.05,
    "temperature_mean": 1.0, "pressure_mean": 1.0,
    "les_enabled": False, "smagorinsky_cs": 0.12,
    "turbulent_prandtl": 0.7,
    "radial_inflow": 0.04, "updraft": 0.12,
    "circulation_scale": 0.035, "tornado_seed": 1.0, "seed": 424242,
}

class CompressibleTornadoSimulation:
    """Periodic compressible ideal-gas solver in conservative variables."""
    def __init__(self, config: Optional[Dict[str, Any]]=None):
        self.config = dict(DEFAULT_COMPRESSIBLE_CONFIG)
        if config:
            extra=set(config)-set(self.config)
            if extra: raise ValueError(f"unknown configuration keys: {sorted(extra)}")
            self.config.update(config)
        c=self.config
        for k in ("dt","gamma","gas_constant","cv","reynolds","prandtl","temperature_mean","pressure_mean","turbulent_prandtl"):
            c[k]=float(c[k])
        c["grid"]=int(c["grid"]); c["steps"]=int(c["steps"])
        c["les_enabled"]=bool(c["les_enabled"])
        if c["grid"] not in (8,16,24,32): raise ValueError("grid must be 8, 16, 24 or 32")
        if c["dt"]<=0 or c["steps"]<0 or c["reynolds"]<=0 or c["prandtl"]<=0: raise ValueError("dt, Reynolds, Prandtl must be positive; steps nonnegative")
        if c["gamma"]<=1 or c["gas_constant"]<=0 or c["cv"]<=0: raise ValueError("invalid ideal-gas constants")
        cv_expected=c["gas_constant"]/(c["gamma"]-1.0)
        if not math.isclose(c["cv"],cv_expected,rel_tol=1e-10,abs_tol=1e-12):
            raise ValueError("calorically perfect gas requires cv = gas_constant/(gamma-1)")
        if c["temperature_mean"]<=0 or c["pressure_mean"]<=0: raise ValueError("mean temperature and pressure must be positive")
        if c["rho_stratification"]<0 or c["rho_stratification"]>=0.5: raise ValueError("rho_stratification must be in [0, 0.5)")
        self.grid=SpectralGrid(c["grid"]); self.time=0.0; self.history=[]
        # Reuse the archive's exact Phi-Gyre-based velocity initialization.
        seed_cfg={"grid":c["grid"],"radial_inflow":c["radial_inflow"],"updraft":c["updraft"],"circulation_scale":c["circulation_scale"],"tornado_seed":c["tornado_seed"],"seed":c["seed"],"steps":0}
        seed_sim=BoussinesqTornadoSimulation(seed_cfg)
        u=self.grid.velocity(seed_sim.u_hat)
        # Smooth periodic density modulation; idealized and not hydrostatic.
        rho=1.0-c["rho_stratification"]*np.cos(self.grid.Z)
        p=np.full_like(rho,c["pressure_mean"])
        T=p/(rho*c["gas_constant"])
        e_internal=c["cv"]*T
        E=e_internal+0.5*np.sum(u*u,axis=0)
        self.q=np.empty((5,c["grid"],c["grid"],c["grid"]),dtype=float)
        self.q[0]=rho; self.q[1:4]=rho[None,...]*u; self.q[4]=rho*E
        self.q=self._filter_state(self.q)
        # Rebuild total energy after filtering rho and momentum so the initial
        # thermodynamic pressure is spatially uniform (up to roundoff).
        rho_f=self.q[0]
        u_f=self.q[1:4]/rho_f[None,...]
        p0=c["pressure_mean"]
        e_int=c["cv"]*p0/c["gas_constant"]
        self.q[4]=np.full_like(rho_f,e_int)+0.5*rho_f*np.sum(u_f*u_f,axis=0)
        self._validate_state(self.q)
        self.history.append(self.diagnostics())

    def _deriv(self, a, axis):
        wave=(self.grid.kx,self.grid.ky,self.grid.kz)[axis]
        return self.grid.ifft(1j*wave*self.grid.fft(a))

    def _filter(self,a):
        return self.grid.ifft(self.grid.fft(a)*self.grid.dealias)

    def _filter_state(self,q):
        out=np.stack([self._filter(q[i]) for i in range(5)])
        return out

    def primitive(self,q=None):
        q=self.q if q is None else q
        rho=q[0]
        if np.min(rho)<=0: raise FloatingPointError("density became non-positive")
        u=q[1:4]/rho[None,...]
        kinetic=0.5*rho*np.sum(u*u,axis=0)
        internal=q[4]-kinetic
        p=(self.config["gamma"]-1.0)*internal
        T=p/(rho*self.config["gas_constant"])
        if np.min(p)<=0 or np.min(T)<=0: raise FloatingPointError("pressure/temperature became non-positive")
        return rho,u,p,T

    def _transport(self,rho,u):
        c=self.config; grad=np.empty((3,3,*rho.shape))
        for i in range(3):
            for j in range(3): grad[i,j]=self._deriv(u[i],j)
        divu=sum(grad[i,i] for i in range(3))
        S=0.5*(grad+np.swapaxes(grad,0,1))
        Sdev=S.copy()
        for i in range(3): Sdev[i,i]-=divu/3.0
        smag=np.sqrt(np.maximum(2*np.sum(Sdev*Sdev,axis=(0,1)),0.0))
        mu=np.full_like(rho,1.0/c["reynolds"])
        if c["les_enabled"]:
            delta=self.grid.length/self.grid.n
            mu=mu+rho*(c["smagorinsky_cs"]*delta)**2*smag
        # Stokes' hypothesis: tau=2 mu S_dev.
        tau=2.0*mu[None,None,...]*Sdev
        cp=c["cv"]+c["gas_constant"]
        conductivity=1.0/(c["reynolds"]*c["prandtl"])*c["gamma"]*c["cv"]
        if c["les_enabled"]:
            conductivity=conductivity+(mu-1.0/c["reynolds"])*(c["cv"]+c["gas_constant"])/c["turbulent_prandtl"]
        return grad,divu,Sdev,smag,tau,conductivity,mu

    def rhs(self,q):
        c=self.config; rho,u,p,T=self.primitive(q)
        grad,divu,S,smag,tau,kcond,mu=self._transport(rho,u)
        rhs=np.zeros_like(q)
        # Conservative mass flux.
        for j in range(3): rhs[0]-=self._deriv(q[j+1],j)
        # Momentum flux: rho*u_i*u_j + p*delta_ij - tau_ij.
        for i in range(3):
            for j in range(3):
                flux=q[i+1]*u[j] - tau[i,j]
                if i==j: flux=flux+p
                rhs[i+1]-=self._deriv(self._filter(flux),j)
        rho_ref=float(np.mean(rho))
        rhs[3]+=(rho-rho_ref)*c["gravity_z"]
        # Total energy flux: (rhoE+p)u - tau.u + conductive heat flux.
        for j in range(3):
            flux=(q[4]+p)*u[j]-sum(tau[i,j]*u[i] for i in range(3))-kcond*self._deriv(T,j)
            rhs[4]-=self._deriv(self._filter(flux),j)
        rhs[4]+=(rho-rho_ref)*u[2]*c["gravity_z"]
        return self._filter_state(rhs)

    def _validate_state(self,q):
        self.primitive(q)
        if not np.all(np.isfinite(q)): raise FloatingPointError("non-finite conservative state")

    def step_once(self):
        dt=self.config["dt"]
        k1=self.rhs(self.q)
        pred=self._filter_state(self.q+dt*k1)
        self._validate_state(pred)
        k2=self.rhs(pred)
        new=self._filter_state(self.q+0.5*dt*(k1+k2))
        self._validate_state(new)
        self.q=new; self.time+=dt
        d=self.diagnostics(); self.history.append(d); return d

    def step(self,steps=None):
        count=self.config["steps"] if steps is None else int(steps)
        for _ in range(count): self.step_once()
        return self.history[-1]

    def diagnostics(self):
        rho,u,p,T=self.primitive()
        mass=float(np.mean(rho)); mom=np.mean(rho[None,...]*u,axis=(1,2,3))
        kinetic=0.5*np.mean(rho*np.sum(u*u,axis=0))
        internal=np.mean(self.q[4])-kinetic
        grad,divu,S,smag,tau,kcond,mu=self._transport(rho,u)
        visc=float(np.mean(np.sum(tau*grad,axis=(0,1))))
        omega=self.grid.vorticity(self.grid.fft(u))
        omega_mag=np.sqrt(np.sum(omega*omega,axis=0))
        dx=(self.grid.X-math.pi+math.pi)%(2*math.pi)-math.pi
        dy=(self.grid.Y-math.pi+math.pi)%(2*math.pi)-math.pi
        radius=np.sqrt(dx*dx+dy*dy)
        core=radius<1.0
        safe_r=np.where(radius>1e-12,radius,1.0)
        radial_velocity=(u[0]*dx+u[1]*dy)/safe_r
        radial_core=float(np.mean(radial_velocity[core])) if np.any(core) else 0.0
        updraft_core=float(np.mean(u[2][core])) if np.any(core) else 0.0
        return {"time":float(self.time),"mass_mean":mass,"momentum_x_mean":float(mom[0]),"momentum_y_mean":float(mom[1]),"momentum_z_mean":float(mom[2]),"total_energy_mean":float(np.mean(self.q[4])),"kinetic_energy":float(kinetic),"internal_energy":float(internal),"density_min":float(np.min(rho)),"density_max":float(np.max(rho)),"pressure_min":float(np.min(p)),"pressure_max":float(np.max(p)),"temperature_min":float(np.min(T)),"temperature_max":float(np.max(T)),"divergence_rms":float(np.sqrt(np.mean(divu**2))),"vorticity_max":float(np.max(omega_mag)),"enstrophy":float(0.5*np.mean(omega_mag**2)),"speed_max":float(np.max(np.sqrt(np.sum(u*u,axis=0)))),"radial_velocity_mean_core":radial_core,"vertical_velocity_mean_core":updraft_core,"viscous_dissipation":visc,"les_enabled":float(c_bool(self.config["les_enabled"])),"dynamic_viscosity_mean":float(np.mean(mu)),"sgs_viscosity_mean":float(np.mean(mu-1.0/self.config["reynolds"]))}

    def export_fields(self,path):
        rho,u,p,T=self.primitive(); path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(path,x=self.grid.X,y=self.grid.Y,z=self.grid.Z,rho=rho,u=u[0],v=u[1],w=u[2],pressure=p,temperature=T,total_energy=self.q[4],time=np.asarray(self.time),config_json=np.asarray(json.dumps(self.config,sort_keys=True)),units=np.asarray("dimensionless; periodic [0,2pi]^3"))
        return path

    def export_dict(self):
        return {"model":"conservative compressible ideal-gas Navier-Stokes, periodic dimensionless box","config":dict(self.config),"history":self.history,"limitations":["periodic idealized domain; no open atmospheric boundaries","periodic density/temperature modulation is not a hydrostatic sounding; gravity is applied as a density-perturbation buoyancy force in a uniformly accelerating frame","dimensionless parameters are not empirically calibrated tornado observations","constant molecular transport coefficients; optional Smagorinsky SGS closure","not a validated real-tornado forecast or reconstruction"]}

def c_bool(x): return bool(x)

def run_resolution_study(base_config, grids=(8,16,24), final_time=0.002):
    out=[]
    for n in grids:
        cfg=dict(base_config); cfg.update(grid=n,steps=0)
        # Keep end time fixed; same nondimensional setup and dt.
        cfg["steps"]=int(round(final_time/cfg["dt"]))
        sim=CompressibleTornadoSimulation(cfg); sim.step()
        out.append({"grid":n,"steps":cfg["steps"],**sim.history[-1]})
    return {"study":"resolution sensitivity at fixed dimensionless final time; not convergence proof","final_time":final_time,"results":out}

def run_dns_les_pair(base_config, final_time=0.002):
    sims={}
    for label,les in (("dns",False),("les",True)):
        cfg=dict(base_config); cfg.update(les_enabled=les,steps=int(round(final_time/cfg["dt"])))
        sims[label]=CompressibleTornadoSimulation(cfg)
    initial_linf=float(np.max(np.abs(sims["dns"].q-sims["les"].q)))
    out={"initial_state_linf_difference":initial_linf,"initial":sims["dns"].diagnostics()}
    for label,sim in sims.items():
        sim.step(); out[label]={"config":dict(sim.config),"final":sim.history[-1]}
    return out

def run_timestep_study(base_config, dts=(2e-5,1e-5,5e-6), final_time=1e-4):
    out=[]
    for dt in dts:
        cfg=dict(base_config); cfg.update(dt=float(dt),steps=int(round(final_time/float(dt))),les_enabled=False)
        sim=CompressibleTornadoSimulation(cfg); sim.step()
        out.append({"dt":float(dt),"steps":cfg["steps"],**sim.history[-1]})
    return {"study":"RK2 timestep sensitivity at fixed dimensionless final time; not a formal order proof","final_time":final_time,"results":out}

if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("--grid",type=int,default=16); ap.add_argument("--dt",type=float,default=2e-4); ap.add_argument("--steps",type=int,default=50); ap.add_argument("--les",action="store_true"); ap.add_argument("--output",type=Path,default=Path("data/compressible_run.json")); ap.add_argument("--fields",type=Path,default=Path("data/compressible_fields.npz")); a=ap.parse_args()
    cfg={"grid":a.grid,"dt":a.dt,"steps":a.steps,"les_enabled":a.les}
    sim=CompressibleTornadoSimulation(cfg); sim.step(); a.output.parent.mkdir(parents=True,exist_ok=True); a.output.write_text(json.dumps(sim.export_dict(),indent=2),encoding="utf8"); sim.export_fields(a.fields); print(json.dumps(sim.history[-1],indent=2))
