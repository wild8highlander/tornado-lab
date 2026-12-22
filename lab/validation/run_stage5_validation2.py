"""Stage 5 Validation 2: acoustic boundaries, moving-lid Couette, radial forcing controls.
All cases are controlled numerical benchmarks, not observational tornado validation.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from core.atmospheric_fv import AtmosphericFiniteVolume

OUT=Path(__file__).resolve().parent/'data'; OUT.mkdir(exist_ok=True)

def fast_step(sim, dt):
    q0=sim.q; k1=sim.rhs(q0); q1=q0+dt*k1; sim.primitive(q1)
    k2=sim.rhs(q1); qn=0.5*(q0+q1+dt*k2); sim.primitive(qn)
    sim.q=qn; sim.time+=dt


def acoustic_case(n, amp_ms, boundary, probe_x_m=(500.,1500.)):
    cfg={'nx':n,'ny':8,'nz':8,'lx_m':6000.,'ly_m':6000.,'lz_m':3000.,
         'characteristic_boundaries':boundary,'velocity_scale_ms':1.0}
    s=AtmosphericFiniteVolume(cfg)
    iz=s.config['nz']//2; jy=s.config['ny']//2
    rho0=s.rho_bg3.copy(); p0=s.p_bg3.copy(); c0=np.sqrt(s.gamma*p0/rho0)
    x0=-1000.; sigma=500.
    dp_line=amp_ms*float(rho0[0,jy,iz]*c0[0,jy,iz])*np.exp(-0.5*((s.x-x0)/sigma)**2)
    dp=np.broadcast_to(dp_line[:,None,None],p0.shape).copy()
    vel=np.zeros((3,*p0.shape)); vel[0]=dp/(rho0*c0)
    s.q=s._conservative(rho0+dp/(c0*c0),vel,p0+dp)
    probes=[]
    for target in probe_x_m:
        ix=int(np.argmin(np.abs(s.x-target))); xp=float(s.x[ix])
        probes.append({'ix':ix,'x':xp,'rho':float(rho0[ix,jy,iz]),'c':float(c0[ix,jy,iz]),'wp':[],'wm':[]})
    dt=0.04; final=22.0; steps=int(round(final/dt))
    for _ in range(steps):
        fast_step(s,dt)
        rr,uu,pp,_=s.primitive()
        for pr in probes:
            du=uu[0,pr['ix'],jy,iz]; dpress=pp[pr['ix'],jy,iz]-p0[pr['ix'],jy,iz]
            pr['wp'].append(du+dpress/(pr['rho']*pr['c']))
            pr['wm'].append(du-dpress/(pr['rho']*pr['c']))
    times=np.arange(1,steps+1)*dt; results=[]
    for pr in probes:
        c=float(c0[0,jy,iz]); t_inc=(pr['x']-x0)/c; t_ref=(2*(s.config['lx_m']/2)-pr['x']-x0)/c
        half_window=1.25*sigma/c
        inc_mask=np.abs(times-t_inc)<half_window; ref_mask=np.abs(times-t_ref)<half_window
        wp=np.asarray(pr['wp']); wm=np.asarray(pr['wm'])
        inc=float(np.max(np.abs(wp[inc_mask]))) if np.any(inc_mask) else float('nan')
        ref=float(np.max(np.abs(wm[ref_mask]))) if np.any(ref_mask) else float('nan')
        results.append({'probe_x_m':pr['x'],'incident_window_center_s':t_inc,'reflected_window_center_s':t_ref,
            'incident_characteristic_peak_ms':inc,'reflected_characteristic_peak_ms':ref,
            'reflection_ratio':ref/inc if inc>0 and np.isfinite(inc) else None,'window_half_width_s':half_window})
    return {'grid_nx':n,'boundary':'linearized_characteristic' if boundary else 'fixed_ambient_reservoir',
            'amplitude_ms':amp_ms,'dt_s':dt,'final_time_s':float(s.time),'steps':steps,'probes':results,
            'caveat':'Single-pulse narrowband estimates; finite-volume dispersion, pulse broadening, stratification, and window overlap limit interpretation.'}


def acoustic_sweep():
    rows=[]
    for n in (48,96):
        for amp in (0.25,1.0):
            for bc in (False,True):
                cache=OUT/f'acoustic_n{n}_a{amp}_b{bc}.json'
                if cache.exists(): row=json.loads(cache.read_text(encoding='utf-8'))
                else:
                    row=acoustic_case(n,amp,bc,(500.,1500.))
                    cache.write_text(json.dumps(row,indent=2),encoding='utf-8')
                rows.append(row)
    paired=[]
    for n in (48,96):
        for amp in (0.25,1.0):
            a=next(x for x in rows if x['grid_nx']==n and x['amplitude_ms']==amp and x['boundary']=='fixed_ambient_reservoir')
            b=next(x for x in rows if x['grid_nx']==n and x['amplitude_ms']==amp and x['boundary']=='linearized_characteristic')
            for pa,pb in zip(a['probes'],b['probes']):
                x=pa['reflection_ratio']; y=pb['reflection_ratio']
                paired.append({'grid_nx':n,'amplitude_ms':amp,'probe_x_m':pa['probe_x_m'],
                    'reservoir_ratio':x,'characteristic_ratio':y,
                    'characteristic_relative_change_percent':100*(y-x)/x})
    return {'design':'2 resolutions x 2 amplitudes x 2 probe positions x 2 boundary conditions; both probes recorded in each run',
            'cases':rows,'paired_comparisons':paired,
            'interpretation':'No boundary is declared superior without consistent reduction across resolutions, amplitudes, and probe locations.'}


def unsteady_couette_case(nz, final_time=0.10):
    # Mathematical low-density gas benchmark chosen to make viscous diffusion resolvable
    # without altering the solver's acoustic CFL restriction. It is not ambient air.
    s=AtmosphericFiniteVolume({'nx':8,'ny':8,'nz':nz,'lx_m':100.0,'ly_m':100.0,'lz_m':1.0,
        'p_surface_pa':1.0,'temperature_k':288.15,'dynamic_viscosity_pa_s':1.81e-5,
        'characteristic_boundaries':False,'periodic_horizontal':True,'top_boundary':'moving_wall','top_wall_velocity_ms':0.01,
        'velocity_scale_ms':1.0})
    rho=s.rho_bg3.copy(); u=np.zeros((3,*rho.shape)); s.q=s._conservative(rho,u,s.p_bg3.copy())
    dt0=s.stable_dt(); steps=0
    while s.time < final_time-1e-14:
        dt=min(dt0,final_time-s.time); fast_step(s,dt); steps+=1
    _,vel,_,_=s.primitive(); prof=np.mean(vel[0],axis=(0,1))
    H=s.config['lz_m']; U=s.config['top_wall_velocity_ms']; mu=s.config['dynamic_viscosity_pa_s']
    rho_mid=float(np.mean(rho)); nu=mu/rho_mid; Fo=nu*s.time/(H*H)
    z=s.z/H; exact=np.full_like(z,U*z)
    for k in range(1,100):
        exact += U*(2*((-1.)**k)/(k*math.pi))*np.sin(k*math.pi*z)*math.exp(-(k*k)*(math.pi**2)*Fo)
    rel_l2=float(np.linalg.norm(prof-exact)/max(np.linalg.norm(exact),1e-30))
    tau_bottom=2*mu*prof[0]/s.dz
    tau_top=2*mu*(U-prof[-1])/s.dz
    # Analytic wall gradients from the unsteady Stokes series.
    sum_bottom=sum(((-1.)**k)*math.exp(-(k*k)*(math.pi**2)*Fo) for k in range(1,200))
    sum_top=sum(math.exp(-(k*k)*(math.pi**2)*Fo) for k in range(1,200))
    tau_b_exact=mu*(U/H)*(1+2*sum_bottom)
    tau_t_exact=mu*(U/H)*(1+2*sum_top)
    return {'nz':nz,'grid':[8,8,nz],'final_time_s':s.time,'steps':steps,'stable_dt_s':dt0,
        'benchmark':'unsteady planar Couette flow, initially at rest, stationary lower wall, moving upper wall',
        'gas_note':'Low-pressure ideal-gas numerical benchmark (p_surface=1 Pa), not a model of ambient atmospheric air.',
        'kinematic_viscosity_m2_s':nu,'fourier_time':Fo,'profile_relative_l2_error':rel_l2,
        'bottom_wall_shear_numeric_pa':float(tau_bottom),'bottom_wall_shear_analytic_pa':float(tau_b_exact),
        'bottom_wall_shear_relative_error':float(abs(tau_bottom-tau_b_exact)/max(abs(tau_b_exact),1e-30)),
        'top_wall_shear_numeric_pa':float(tau_top),'top_wall_shear_analytic_pa':float(tau_t_exact),
        'top_wall_shear_relative_error':float(abs(tau_top-tau_t_exact)/max(abs(tau_t_exact),1e-30)),
        'profile_numeric_ms':prof.tolist(),'profile_analytic_ms':exact.tolist(),'z_cell_m':s.z.tolist()}


def radial_case(kind, steps=12, dt=0.02):
    s=AtmosphericFiniteVolume({'nx':24,'ny':24,'nz':12,'lx_m':6000.,'ly_m':6000.,'lz_m':3000.,
        'velocity_scale_ms':1.0,'radial_inflow':0.0,'updraft':0.0,'circulation_scale':0.0})
    r=np.sqrt(s.X*s.X+s.Y*s.Y); sigma=900.; p=s.p_bg3.copy(); rho=s.rho_bg3.copy()
    if kind in ('pressure_only','vortex_plus_pressure'):
        deficit=600.*np.exp(-0.5*(r/sigma)**2)
        p=p-deficit; rho=p/(s.R*s.config['temperature_k'])
    if kind in ('vortex_only','vortex_plus_pressure'):
        vt=8.0*(r/sigma)*np.exp(-0.5*(r/sigma)**2)
    else: vt=np.zeros_like(r)
    u=np.zeros((3,*rho.shape)); mask=r>0
    u[0,mask]=-vt[mask]*s.Y[mask]/r[mask]
    u[1,mask]= vt[mask]*s.X[mask]/r[mask]
    s.q=s._conservative(rho,u,p)
    iz=s.config['nz']//2; ann=(r>250.)&(r<2200.)
    def means():
        _,v,_,_=s.primitive(); rr=np.sqrt(s.X*s.X+s.Y*s.Y); ur=np.zeros_like(rr); m=rr>0
        ur[m]=(v[0][m]*s.X[m]+v[1][m]*s.Y[m])/rr[m]
        return float(np.mean(ur[:,:,iz][ann[:,:,iz]])),float(np.mean(v[0,:,:,iz][ann[:,:,iz]]**2+v[1,:,:,iz][ann[:,:,iz]]**2)**0.5)
    ur0, speed0=means(); init_radial=float(np.max(np.abs(u[0]*s.X/np.maximum(r,1e-30)+u[1]*s.Y/np.maximum(r,1e-30))))
    for _ in range(steps): fast_step(s,dt)
    urf,speedf=means()
    return {'case':kind,'grid':[24,24,12],'dt_s':dt,'steps':steps,'final_time_s':s.time,
        'initial_radial_velocity_max_abs_ms':init_radial,'initial_annular_mean_radial_velocity_ms':ur0,
        'final_annular_mean_radial_velocity_ms':urf,'initial_annular_horizontal_speed_rms_ms':speed0,
        'final_annular_horizontal_speed_rms_ms':speedf,
        'initial_pressure_deficit_peak_pa':600. if kind in ('pressure_only','vortex_plus_pressure') else 0.,
        'initial_peak_azimuthal_speed_ms':float(np.max(vt)),
        'interpretation':{'vortex_only':'No initial radial velocity or imposed pressure deficit; centrifugal response is allowed.',
                          'pressure_only':'Pressure-gradient control with no initial swirl.',
                          'vortex_plus_pressure':'Combined swirl and pressure-deficit control.'}[kind]}


if __name__=='__main__':
    couette=[]
    for n in (16,32):
        cache=OUT/f'couette_n{n}.json'
        if cache.exists(): row=json.loads(cache.read_text(encoding='utf-8'))
        else:
            row=unsteady_couette_case(n)
            cache.write_text(json.dumps(row,indent=2),encoding='utf-8')
        couette.append(row)
    radial_cache=OUT/'stage5_validation2_radial.json'
    if radial_cache.exists(): radial=json.loads(radial_cache.read_text(encoding='utf-8'))
    else:
        radial=[radial_case(k) for k in ('vortex_only','pressure_only','vortex_plus_pressure')]
        radial_cache.write_text(json.dumps(radial,indent=2),encoding='utf-8')
    result={'stage':'5-validation-2','acoustic_sweep':acoustic_sweep(),
            'unsteady_couette':couette,'radial_controls':radial,
            'limitations':['Acoustic ratios are narrowband single-pulse estimates, not broadband boundary certification.',
                'Couette benchmark uses a deliberately low-pressure ideal gas to make viscous diffusion computationally resolvable; it validates the numerical wall treatment, not atmospheric boundary-layer physics.',
                'Radial controls are short idealized experiments; a nonzero radial response is not evidence of a self-sustaining tornado.',
                'No empirical observations or calibration are used.']}
    path=OUT/'stage5_validation2.json'; path.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))
