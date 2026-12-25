"""v16: anelastic active-density perturbation and a neutral rough-wall stress.

The v15 tube classifier is a passive observer. Neither Q nor Pi enters the RHS.
"""
import numpy as np

from .dynamic_funnel import tendencies
from .mass_flow import flow, ControlVector, UTC
from .screw import screw_pair
from .resolved_needles import invariants, Tracker


def drag_coefficient(z0, dz):
    """Neutral log layer: first velocity sample at dz/2, z0=0 means off."""
    if not 0 <= z0 < dz/2 or not np.isfinite(dz):
        raise ValueError('Require 0 <= z0 < first-cell height')
    return (0.4/np.log((dz/2)/z0))**2 if z0 else 0.


def surface_stress(u, rho, cd):
    bottom = u[:2,:,:,0]
    return -cd*rho[:,:,0]*np.hypot(*bottom)*bottom


def density_rhs(chi, u, rho, h, diffusivity):
    """Closed FV transport of rho_ref * chi: upwind plus centred diffusion."""
    out = np.zeros_like(chi)
    for i, dx in enumerate(h):
        a = [slice(None)]*3
        a[i] = slice(None,-1)
        l = tuple(a)
        a[i] = slice(1,None)
        r = tuple(a)
        m = .5*(rho[l]*u[i][l]+rho[r]*u[i][r])
        flux = (m*np.where(m>=0,chi[l],chi[r])
                - .5*diffusivity*(rho[l]+rho[r])*(chi[r]-chi[l])/dx)/dx
        out[l] -= flux
        out[r] += flux
    return out/rho


def baroclinic(rho, p, h):
    """Reconstructed total-pressure diagnostic, not an additional body force."""
    if not np.all(rho > 0):
        raise ValueError('Positive density required')
    return np.cross(np.gradient(rho,*h,edge_order=2),
                    np.gradient(p,*h,edge_order=2),axis=0)/rho**2


def buoyancy_curl(chi, gravity, h):
    x,y = np.gradient(chi,*h[:2],axis=(0,1),edge_order=2)
    return np.stack([-gravity*y,gravity*x,np.zeros_like(x)])


def competition(obj, nu):
    """Half the minor PCA width, not the distance to the vortex axis."""
    if not 0 < nu < np.inf or not 0 < obj['min_width_m'] < np.inf:
        raise ValueError('Positive finite viscosity and width required')
    a = obj['min_width_m']/2
    rate = nu/a**2
    return dict(a_m=float(a), diffusion_s1=float(rate), pi=float(obj['stretch_s1']/rate))


def run(*, shape=(60,60,24), radius=300., dt=.075, steps=120, sample_every=4,
        z0=.1, contrast=3., nu=18., diffusivity=6., utc=UTC):
    """Unseeded, fixed reference mass. contrast in K is the peak thermal scale per sign."""
    if not (0 < dt < np.inf and 0 < nu < np.inf and 0 <= diffusivity < np.inf
            and 0 <= contrast <= 15 and steps>=1 and sample_every>=1 and min(shape)>=8):
        raise ValueError('Invalid experiment parameters')
    cfg = ControlVector(domain_radius_m=radius, z_top_m=480.)
    s = flow(cfg,shape,utc,needles=False)
    rho,grid,g = s['rho'],s['grid'],s['gravity']
    h = np.array(grid.spacing)
    cd = drag_coefficient(z0,h[2])
    s['survival'] = np.ones_like(rho)
    pair = screw_pair(s,1,.05)
    pair.eliminate_zeros()
    u = s['velocity']
    v = u*np.array([.85,.85,.75])[:,None,None,None]
    # One smooth thermal contrast only: warm ascending core, cold descending channel.
    channel = np.exp(-(s['R']/cfg.R_pierce_m)**2)
    chi = -(contrast/300.)*np.tanh(u[2]/3.)*channel
    initial = np.sum(rho*chi)
    core = (s['R']<=2*cfg.R_pierce_m) & (s['R']>0)
    core[:,:,[0,-1]] = False
    trackers = [Tracker(t) for t in (.00075,.001,.00125,.002)]
    samples = []

    def rhs(a,b,x):
        speed = np.array([max(abs(a[j]).max(),abs(b[j]).max()) for j in range(3)])
        rate = np.sum(speed/h)+2*max(nu,6.,diffusivity)*np.sum(1/h**2)+.7
        rate += 2*cd*np.hypot(*speed[:2])/h[2]
        if not np.isfinite(rate) or dt*rate > .85:
            raise ValueError('Reduce dt for advection, stress, diffusion or interphase exchange')
        tau = surface_stress(a,rho,cd)
        force = np.zeros_like(a)
        force[:2,:,:,0] = tau/h[2]
        force[2] = -rho*g*x
        du,dv,p = tendencies(s,a,b,pair,nu,extra_force=force)
        return du,dv,density_rhs(x,a,rho,h,diffusivity),p,tau

    def observe(t,p,tau):
        fields = invariants(u,h)
        objects = []
        for tr in trackers:
            tr.observe(fields,s['axes'],t)
            found = tr.frames[-1]['objects']
            for obj in found:
                obj.update(competition(obj,nu))
                obj['wall_adjacent'] = min(obj['min_wall_cells']) <= 1
            objects.append(found)
        buoy = buoyancy_curl(chi,g,h)
        baro = baroclinic(rho*(1+chi),s['p_bg']+p,h)
        rms = lambda f: float(np.sqrt(np.sum(f[:,core]**2,axis=0).mean()))
        shear = (u[:2,:,:,1]-u[:2,:,:,0])/h[2]
        return dict(time_s=t, objects_by_q=objects,
            ground_power_w=float(np.sum(tau*u[:2,:,:,0])*h[0]*h[1]),
            shear_rms_s1=float(np.sqrt(np.mean(np.sum(shear**2,axis=0)))),
            baroclinic_rms_s2=rms(baro), buoyancy_curl_rms_s2=rms(buoy),
            buoyancy_peak_s2=float(np.linalg.norm(buoy[:,core],axis=0).max()),
            omega_horizontal_rms_s1=rms(fields[1][:2]),
            w_max_ms=float(u[2].max()), chi_min=float(chi.min()),chi_max=float(chi.max()),
            anomaly_mass_error_kg=float(abs(np.sum(rho*chi)-initial)*np.prod(h)),
            div_max=float(abs(grid.div(rho*u)).max()))

    for i in range(steps+1):
        du,dv,dc,p,tau = rhs(u,v,chi)
        if i%sample_every==0 or i==steps:
            samples.append(observe(i*dt,p,tau))
        if i == steps:
            break
        du2,dv2,dc2,_,_ = rhs(u+dt*du,v+dt*dv,chi+dt*dc)
        u = u+.5*dt*(du+du2)
        v = v+.5*dt*(dv+dv2)
        chi = chi+.5*dt*(dc+dc2)
    return dict(shape=shape,spacing_m=h.tolist(),z0_m=z0,cd=cd,contrast_k=contrast,nu=nu,
                diffusivity=diffusivity,utc=utc,dt_s=dt,steps=steps,frames=samples,
                thresholds=[t.report() for t in trackers])
