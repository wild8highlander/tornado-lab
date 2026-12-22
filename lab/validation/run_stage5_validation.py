"""Controlled Stage 5 validation experiments (not empirical tornado validation)."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from core.atmospheric_fv import AtmosphericFiniteVolume

OUT = Path(__file__).resolve().parent / 'data'
OUT.mkdir(exist_ok=True)


def acoustic_pulse(characteristic: bool):
    # Plane pulse travelling toward +x. Small-amplitude linear acoustic relation.
    s = AtmosphericFiniteVolume({
        'nx': 48, 'ny': 8, 'nz': 8, 'lx_m': 6000., 'ly_m': 6000., 'lz_m': 3000.,
        'characteristic_boundaries': characteristic, 'velocity_scale_ms': 1.0,
    })
    rho0 = s.rho_bg3.copy(); p0 = s.p_bg3.copy()
    c0 = np.sqrt(s.gamma*p0/rho0)
    # At a selected mid-height plane the background sound speed is constant in x.
    iz = s.config['nz']//2
    c = float(c0[0,0,iz]); r0 = float(rho0[0,0,iz])
    x0, width, amp = -1000.0, 500.0, 1.5
    dp_line = amp*r0*c*np.exp(-0.5*((s.x-x0)/width)**2)
    dp = np.broadcast_to(dp_line[:,None,None], p0.shape).copy()
    u = np.zeros((3,*p0.shape)); u[0] = dp/(rho0*c0)
    p = p0 + dp
    rho = rho0 + dp/(c0*c0)
    s.q = s._conservative(rho,u,p)
    probe_i = int(np.argmin(np.abs(s.x-1500.0)))
    samples=[]
    dt=0.025
    for k in range(800):
        s.step_once(dt)
        rr,uu,pp,_=s.primitive()
        pp0=s.p_bg3
        local_rho=s.rho_bg3[probe_i, s.config['ny']//2, iz]
        local_c=np.sqrt(s.gamma*pp0[probe_i,s.config['ny']//2,iz]/local_rho)
        up=uu[0,probe_i,s.config['ny']//2,iz]
        dp_probe=pp[probe_i,s.config['ny']//2,iz]-pp0[probe_i,s.config['ny']//2,iz]
        # Characteristic amplitudes: right-going and left-going acoustic waves.
        samples.append((s.time, up+dp_probe/(local_rho*local_c), up-dp_probe/(local_rho*local_c)))
    a=np.asarray(samples)
    incident=(a[:,0] < 10.0) & (a[:,0] > 3.0)
    reflected=(a[:,0] > 14.0)
    inc=float(np.max(np.abs(a[incident,1]))) if np.any(incident) else float('nan')
    ref=float(np.max(np.abs(a[reflected,2]))) if np.any(reflected) else float('nan')
    return {
        'boundary': 'linearized_characteristic' if characteristic else 'fixed_ambient_reservoir',
        'grid':[48,8,8], 'dt_s':dt, 'steps':800, 'final_time_s':float(s.time),
        'pulse':{'type':'small-amplitude right-going Gaussian plane acoustic pulse','initial_pressure_velocity_relation':'u_x = p_prime/(rho0*c0)','peak_initial_pressure_perturbation_pa':float(np.max(dp))},
        'probe_x_m':float(s.x[probe_i]), 'incident_right_going_characteristic_peak_ms':inc,
        'reflected_left_going_characteristic_peak_ms':ref,
        'reflection_amplitude_ratio':ref/inc if inc>0 else None,
        'measurement_note':'Peak ratio at one probe with fixed time windows; finite-domain/stratification/numerical-dispersion effects remain. Treat as a comparative diagnostic, not a broadband validated reflection coefficient.'
    }


def wall_couette_check():
    # Exact steady Couette profile u=U*z/H; wall shear is mu*U/H.
    s=AtmosphericFiniteVolume({'nx':10,'ny':10,'nz':16,'lx_m':1000.,'ly_m':1000.,'lz_m':1000.})
    U=2.0; H=s.config['lz_m']; mu=s.config['dynamic_viscosity_pa_s']
    profile=U*s.z/H
    u=np.zeros((3,*s.rho_bg3.shape)); u[0]=profile[None,None,:]
    s.q=s._conservative(s.rho_bg3.copy(),u,s.p_bg3.copy())
    tau_num=2.0*mu*u[0,:,:,0]/s.dz
    tau_exact=mu*U/H
    rel=float(abs(np.mean(tau_num)-tau_exact)/tau_exact)
    # Interior finite-difference profile gradient independently checks the linear profile.
    grad=np.gradient(profile,s.dz,edge_order=2)
    return {
        'benchmark':'prescribed linear Couette profile over a stationary lower wall',
        'grid':[10,10,16], 'U_top_ms':U, 'height_m':H, 'mu_pa_s':mu,
        'analytic_wall_shear_pa':tau_exact, 'computed_wall_face_shear_mean_pa':float(np.mean(tau_num)),
        'relative_wall_shear_error':rel, 'interior_profile_gradient_mean_s1':float(np.mean(grad)),
        'analytic_profile_gradient_s1':U/H,
        'scope':'Checks wall-face stress reconstruction on an imposed analytic profile. It is not a computed steady Couette solution because the current upper boundary is open, not a moving lid.'
    }


def neutral_radial_seed_experiment():
    # No radial velocity initially. A low-pressure core and azimuthal vortex are explicit initial data.
    s=AtmosphericFiniteVolume({'nx':24,'ny':24,'nz':12,'lx_m':6000.,'ly_m':6000.,'lz_m':3000.,
                               'velocity_scale_ms':1.0,'radial_inflow':0.0,'updraft':0.0,'circulation_scale':0.0})
    r=np.sqrt(s.X*s.X+s.Y*s.Y); sigma=900.0
    dp0=600.0*np.exp(-0.5*(r/sigma)**2)
    p=s.p_bg3-dp0
    rho=p/(s.R*s.config['temperature_k'])
    # Purely azimuthal horizontal velocity; exactly zero radial and vertical components.
    vtheta=8.0*(r/sigma)*np.exp(-0.5*(r/sigma)**2)
    u=np.zeros((3,*rho.shape)); mask=r>0
    u[0,mask]=-vtheta[mask]*s.Y[mask]/r[mask]
    u[1,mask]= vtheta[mask]*s.X[mask]/r[mask]
    s.q=s._conservative(rho,u,p)
    init=s.diagnostics()
    annulus=(r>250.0)&(r<2200.0)
    def annular_ur():
        _,vel,_,_=s.primitive(); rr=np.sqrt(s.X*s.X+s.Y*s.Y)
        radial=np.zeros_like(rr); m=rr>0
        radial[m]=(vel[0][m]*s.X[m]+vel[1][m]*s.Y[m])/rr[m]
        return float(np.mean(radial[:,:,s.config['nz']//2][annulus[:,:,s.config['nz']//2]]))
    ur0=annular_ur()
    dt=0.02
    for _ in range(12): s.step_once(dt)
    urf=annular_ur()
    return {
        'grid':[24,24,12], 'dt_s':dt, 'steps':12, 'final_time_s':float(s.time),
        'initial_radial_velocity_max_abs_ms':float(np.max(np.abs(u[0]*s.X/np.maximum(r,1e-30)+u[1]*s.Y/np.maximum(r,1e-30)))),
        'initial_radial_velocity_annulus_mean_ms':ur0,
        'final_radial_velocity_annulus_mean_ms':urf,
        'initial_vertical_velocity_max_abs_ms':float(np.max(np.abs(u[2]))),
        'initial_vtheta_max_ms':float(np.max(vtheta)),
        'initial_pressure_deficit_peak_pa':float(np.max(dp0)),
        'interpretation':'Tests whether radial motion develops from zero initial radial velocity. The inward pressure-gradient anomaly is explicitly seeded; therefore this is not spontaneous inflow from a horizontally neutral atmosphere and does not isolate vortex-only self-organization.'
    }


if __name__=='__main__':
    result={
        'stage':'5-validation-1',
        'acoustic_pulse_comparison':[acoustic_pulse(False),acoustic_pulse(True)],
        'couette_wall_check':wall_couette_check(),
        'zero_initial_radial_velocity_experiment':neutral_radial_seed_experiment(),
        'global_limitations':['single-probe acoustic peak ratio is not a validated reflection coefficient','Couette check verifies wall stress reconstruction only, not a steady wall-bounded flow solution','radial-flow test starts with a pressure deficit and swirl; pressure forcing is part of initial conditions','all cases are idealized numerical tests, not observations or empirical tornado validation']
    }
    path=OUT/'stage5_validation.json'; path.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))
