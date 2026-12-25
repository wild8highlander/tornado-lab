"""v14: projected, fixed-density, two-velocity initial-value experiment."""
import numpy as np
from scipy.ndimage import map_coordinates
from .mass_flow import MassGrid, flow, ControlVector, UTC
from .screw import angular, screw_pair
from .cone_modes import cone_modes


def peak_profile(s):
    """Radius of peak signed azimuthal mean around fixed axis. No edge extrapolation."""
    axes = s['axes']
    dr = min(s['grid'].spacing[:2])/4
    radii = np.arange(dr, min(axes[0][-1], axes[1][-1]), dr)
    phi = np.arange(64)*np.pi/32
    x, y = (radii[:, None]*f(phi) for f in (np.cos, np.sin))
    points = np.broadcast_arrays(*[((p-axes[i][0])/s['grid'].spacing[i])[..., None]
                                   for i, p in enumerate((x, y))], np.arange(len(axes[2])))
    ux, uy = [map_coordinates(u, points, order=1) for u in s['velocity'][:2]]
    mean = (uy*np.cos(phi)[None,:,None]-ux*np.sin(phi)[None,:,None]).mean(axis=1)
    i = np.argmax(mean, axis=0)
    if np.any((i == 0) | (i == len(radii)-1) | (mean.max(axis=0) <= 0)):
        raise ValueError('Unresolved circulation peak: check axis, domain or grid')
    k = np.arange(len(i))
    l, c, r = mean[i-1,k], mean[i,k], mean[i+1,k]
    shift = .5*(l-r)/(l-2*c+r)
    return radii[i]+shift*dr, c+.25*shift*(r-l)


def tendencies(s, u, v, pair, nu, *, extra_force=None):
    """Air momentum flux tensor, particle material derivative, then mutual drag."""
    grid, rho = s['grid'], s['rho']
    force, dv = np.zeros_like(u), np.zeros_like(v)
    for i, h in enumerate(grid.spacing):
        lo, hi = [slice(None)]*3, [slice(None)]*3
        lo[i], hi[i] = slice(None,-1), slice(1,None)
        a, b = tuple(lo), tuple(hi)
        left, right = (slice(None),)+a, (slice(None),)+b
        m = .5*(rho[a]*u[i][a]+rho[b]*u[i][b])
        # Central transport and diffusive flux on each shared internal face.
        f = (.5*m*(u[left]+u[right]) - .5*nu*(rho[a]+rho[b])*(u[right]-u[left])/h)/h
        force[left] -= f
        force[right] += f
        # Pressureless velocity field, not a transported concentration.
        d = (v[right]-v[left])/h
        dv[left] += (6./h - np.minimum(v[i][a], 0))*d
        dv[right] -= (6./h + np.maximum(v[i][b], 0))*d
    force[0] += s['cfg'].coriolis_f*rho*u[1]
    force[1] -= s['cfg'].coriolis_f*rho*u[0]
    du_drag, dv_drag = (pair @ np.r_[u.ravel(), v.ravel()]).reshape((2,)+u.shape)
    force += rho*du_drag
    if extra_force is not None:
        force += extra_force
    dm, pressure = grid.project(force, pressure=True)
    return dm/rho, dv+dv_drag, pressure


def local_spectrum(s, nu, loading, hand, horizon):
    """Small lower-core window on the live grid, with current phase velocities."""
    nx, ny, nz = s['rho'].shape
    box = (slice(nx//2-6,nx//2+6), slice(ny//2-6,ny//2+6), slice(0,6))
    sub = {key:s[key][box] for key in ('rho','rc','R','X','Y','survival')}
    for key in ('velocity','debris'):
        sub[key] = s[key][(slice(None),)+box]
    sub.update(cfg=s['cfg'], axes=tuple(a[b] for a,b in zip(s['axes'], box)),
               grid=MassGrid(sub['rho'].shape,s['grid'].spacing))
    return cone_modes(sub, radius_factor=1.15, nu=nu, loading=loading,
                      handedness=hand, seconds=horizon)


def simulate(*, shape=(32,32,16), dt=.1, steps=60, needles=True, loading=.05,
             hand=1, nu=18., spectrum_every=0, utc=UTC,
             observer=None, domain_radius_m=200.):
    """SSP-RK2, fixed T1 density and uniform loading. Zero loading = one-way tracers."""
    if (not 0 < dt < np.inf or not 0 <= loading < np.inf or not 0 <= nu < np.inf
            or not isinstance(steps,int) or steps < 1 or min(shape)<12
            or not isinstance(spectrum_every,int) or spectrum_every<0):
        raise ValueError('Invalid grid, time, loading, viscosity or spectrum interval')
    if spectrum_every and loading == 0:
        raise ValueError('Two-phase modal norm requires nonzero loading')
    if needles not in (True, False, 'resolved'):
        raise ValueError('Use True (seeded), False (control), or resolved')
    cfg = ControlVector(domain_radius_m=domain_radius_m, z_top_m=480.)
    resolved = needles == 'resolved'
    s = flow(cfg, shape, utc, False if resolved else needles)
    if resolved:
        # No preassigned needle sites, synthetic curl, or empirical survival mask.
        # Uniform prefactor for the interphase drag; detection never drives the RHS.
        s['survival'] = np.ones_like(s['rho'])
    grid, rho = s['grid'], s['rho']
    u = s['velocity']
    v = u*np.array([.85,.85,.75])[:,None,None,None]
    pair = screw_pair(s, hand, loading)
    pair.eliminate_zeros()
    h = np.asarray(grid.spacing)
    origin = np.array([a[0] for a in s['axes']])[:,None]
    phi = np.arange(16)*np.pi/8
    xyz = np.array([35*np.cos(phi),35*np.sin(phi),np.full_like(phi,60.)])
    frames = []

    def sample(w, p):
        coords = (p-origin)/h[:,None]
        if np.any(coords < 0) or np.any(coords > np.array(shape)[:,None]-1):
            raise ValueError('Tracer left the interpolation domain')
        return np.stack([map_coordinates(a,coords,order=1) for a in w])

    def rhs(a,b):
        rate = sum(max(abs(a[j]).max(),abs(b[j]).max())/h[j] for j in range(3))
        limit = dt*(rate + 2*max(nu,6.)*np.sum(1/h**2) + 2*(1+loading)/3)
        if not np.isfinite(limit) or limit > .85:
            raise ValueError('Reduce dt: transport/diffusion/drag step too large')
        return tendencies(s,a,b,pair,nu)

    for step in range(steps+1):
        du, dv, p = rhs(u,v)
        s.update(velocity=u, debris=v, mass=rho*u)
        rc, peak = peak_profile(s)
        s['rc'] = np.broadcast_to(rc,rho.shape)
        frame = dict(time_s=step*dt, rc_m=rc.tolist(), swirl_ms=peak.tolist(),
                     xyz_m=xyz.T.round(5).tolist(), w_max_ms=float(u[2].max()),
                     p_min_pa=float(p.min()), div_max=float(abs(grid.div(s['mass'])).max()),
                     air_L_kg_m2_s=float(np.sum(rho*angular(s,u))*np.prod(h)),
                     particle_L_kg_m2_s=float(loading*np.sum(rho*angular(s,v))*np.prod(h)))
        if spectrum_every and (step%spectrum_every==0 or step==steps):
            frame['spectrum'] = local_spectrum(s,nu,loading,hand,dt)
        if observer is not None:
            observer(s, frame)
        frames.append(frame)
        if step == steps:
            break
        ue, ve = u+dt*du, v+dt*dv
        du2, dv2, _ = rhs(ue,ve)
        x1 = sample(u,xyz)
        xyz += .5*dt*(x1+sample(ue,xyz+dt*x1))
        u = u+.5*dt*(du+du2)
        v = v+.5*dt*(dv+dv2)
    return dict(shape=list(shape), utc=utc, z_m=s['axes'][2].tolist(), dt=dt, needles=needles,
                loading=loading, hand=hand, nu=nu, spectrum_every=spectrum_every, frames=frames)
