"""v10 angular-momentum transport and v11 two-way, passive helical drag."""
import numpy as np
from scipy import sparse
from scipy.ndimage import map_coordinates
from scipy.sparse.linalg import expm_multiply


def angular(s, v):
    return s['X']*v[1] - s['Y']*v[0]


def transport_operator(s):
    """FV donor-cell operator on specific axial momentum with frozen mass flux."""
    rho = s['rho']
    ids = np.arange(rho.size).reshape(rho.shape)
    blocks = []
    for axis, h in enumerate(s['grid'].spacing):
        idx = np.moveaxis(ids, axis, 0)
        l, r = idx[:-1].ravel(), idx[1:].ravel()
        m = s['mass'][axis].ravel()
        flux = (m[l]+m[r])/(2*h)
        donor = np.where(flux >= 0, l, r)
        blocks.append(sparse.csr_matrix((np.r_[-flux, flux], (np.r_[l, r], np.tile(donor, 2))),
                                        shape=(rho.size, rho.size)))
    return (sparse.diags(1/rho.ravel()) @ sum(blocks)).tocsr()


def track(s, seconds=12., dt=0.1, count=16, start_z=60.):
    """Passive angular momentum; trajectories see updated swirl, fixed radial and z wind."""
    if not (np.isfinite(seconds) and seconds > 0 and np.isfinite(dt) and dt > 0 and count > 0):
        raise ValueError('Positive time, step and count required')
    op = transport_operator(s)
    rate = float(np.max(-op.diagonal()))
    steps = int(np.ceil(seconds * max(1/dt, rate/0.8)))
    dt = seconds / steps
    v = s['velocity']
    ell0 = angular(s, v).ravel()
    ell = ell0.copy()
    rho = s['rho'].ravel()
    origin = np.array([a[0] for a in s['axes']])[:, None]
    h = np.array(s['grid'].spacing)[:, None]
    theta = 2*np.pi*np.arange(count)/count
    r = s['cfg'].r0_m
    xyz = np.array([r*np.cos(theta), r*np.sin(theta), np.full(count, start_z)])
    paths = [xyz.T.copy()]
    inv_r2 = np.divide(1., s['R']**2, out=np.zeros_like(s['R']), where=s['R'] > 0)

    def sample(pos, delta):
        coord = (pos-origin)/h
        return np.array([map_coordinates(field, coord, order=1, mode='constant', cval=np.nan)
                         for field in (v[0]-s['Y']*delta, v[1]+s['X']*delta, v[2])])

    for _ in range(steps):
        # SSP-RK2 for the transported scalar, midpoint for particle paths.
        k = op @ ell
        delta = (ell-ell0).reshape(s['R'].shape)*inv_r2
        mid = xyz + 0.5*dt*sample(xyz, delta)
        xyz += dt*sample(mid, delta + (0.5*dt*k).reshape(delta.shape)*inv_r2)
        paths.append(xyz.T.copy())
        ell += 0.5*dt*(k + op @ (ell+dt*k))
    paths = np.array(paths)
    valid = np.isfinite(paths).all(axis=(0, 2))
    phase = np.unwrap(np.arctan2(paths[:, :, 1], paths[:, :, 0]), axis=0)
    turns = (phase[-1]-phase[0])/(2*np.pi)
    rise = paths[-1, :, 2]-paths[0, :, 2]
    return dict(paths=paths, valid=valid, turns=turns, rise=rise, dt=dt,
                ell=ell.reshape(s['rho'].shape), cfl=rate*dt,
                drift=float(abs(rho @ (ell-ell0))/max(rho @ abs(ell0), 1e-30)))


def screw_pair(s, handedness=1, loading=0.05, tau=3., pitch_deg=30.):
    """Velocity-state 6N matrix. Particle bulk density = loading * air density.

    K = survival/tau (I + t t^T); t follows a local helix. Handedness zero
    removes only the off-diagonal terms, retaining identical diagonal drag.
    """
    if (handedness not in (-1, 0, 1) or not 0 <= pitch_deg <= 90
            or not (0 <= loading < np.inf and 0 < tau < np.inf)):
        raise ValueError('Invalid screw parameters')
    r = s['R'].ravel()
    a = np.deg2rad(pitch_deg)
    b = np.divide(np.cos(a), r, out=np.zeros_like(r), where=r > 0)
    t = [-s['Y'].ravel()*b, s['X'].ravel()*b, np.full_like(r, np.sin(a))]
    rate = s['survival'].ravel()/tau
    k = sparse.bmat([[sparse.diags(rate*((i == j) + t[i]*t[j]*(handedness if (i==2) != (j==2) else 1)))
                      for j in range(3)] for i in range(3)], format='csr')
    return sparse.bmat([[-loading*k, loading*k], [k, -k]], format='csr')


def exchange(s, handedness=1, loading=0.05, seconds=2., **kwargs):
    if not 0 <= seconds < np.inf:
        raise ValueError('Invalid time')
    u = s['velocity']
    v = u * np.array([.85, .85, .75])[:, None, None, None]
    pair = screw_pair(s, handedness, loading, **kwargs)
    un, vn = expm_multiply(seconds*pair, np.r_[u.ravel(), v.ravel()]).reshape((2,)+u.shape)
    rho = s['rho']
    energy = lambda x, y: np.sum(rho*(x*x + loading*y*y))/2
    return dict(air=un, debris=vn, delta_air=un-u, delta_debris=vn-v,
                momentum_error=float(abs(rho*((un-u)+loading*(vn-v))).max()),
                energy_ratio=float(energy(un, vn)/energy(u, v)))
