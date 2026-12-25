"""v9: a T1 reference density and a closed-box FV projection of mass flux."""
from pathlib import Path
import sys

import numpy as np
from scipy import sparse

from .config import ControlVector
from .lab_3d import assemble_full_3d_state
from .mirror_hyperbolas import HyperbolaConfig
from .needles_twist import divergence_free_needle_perturbation_3d
from .sounding_balance import SOUNDINGS

UTC = '2013-05-20T12:00:00Z'


def divergence_1d(n, h):
    # Average cell flux to interior faces. Boundary faces carry zero flux.
    avg = sparse.diags([0.5, 0.5], [0, 1], shape=(n-1, n))
    return (sparse.diags([1/h, -1/h], [0, -1], shape=(n, n-1)) @ avg).tocsr()


class MassGrid:
    def __init__(self, shape, spacing):
        self.shape = shape
        self.spacing = spacing
        self.ops = [divergence_1d(n, h) for n, h in zip(shape, spacing)]
        # Tensor diagonalisation avoids a 3-D sparse direct factorisation.
        pairs = [np.linalg.eigh((d @ d.T).toarray()) for d in self.ops]
        self.basis = [v for _, v in pairs]
        a, b, c = (w for w, _ in pairs)
        self.lam = a[:, None, None] + b[None, :, None] + c[None, None, :]
        self.lam[0, 0, 0] = np.inf  # constant gauge

    @staticmethod
    def apply(op, field, axis):
        x = np.moveaxis(field, axis, 0)
        y = (op @ x.reshape(len(x), -1)).reshape(x.shape)
        return np.moveaxis(y, 0, axis)

    def div(self, mass):
        return sum(self.apply(d, mass[i], i) for i, d in enumerate(self.ops))

    def project(self, mass, *, pressure=False):
        """For a momentum tendency also return pressure: gradient = -D.T."""
        p = self.div(mass)
        for i, v in enumerate(self.basis):
            p = self.apply(v.T, p, i)
        p /= self.lam
        for i, v in enumerate(self.basis):
            p = self.apply(v, p, i)
        projected = mass - np.stack([self.apply(d.T, p, i) for i, d in enumerate(self.ops)])

        return (projected, -p) if pressure else projected

    def matrix(self):
        blocks = []
        for i, d in enumerate(self.ops):
            left = sparse.eye(int(np.prod(self.shape[:i])))
            right = sparse.eye(int(np.prod(self.shape[i+1:])))
            blocks.append(sparse.kron(left, sparse.kron(d, right)))
        return sparse.hstack(blocks, format='csr')


def flow(cfg=ControlVector(), shape=(32, 32, 32), utc=UTC, needles=True, warm=True, sigma_m=45.):
    """Sample the cone and curl on the actual cell centres of the T1 solver."""
    lab = str(Path(__file__).resolve().parents[3] / 'lab')
    if lab not in sys.path:
        sys.path.insert(0, lab)
    from moisture import MoistAtmosphericFiniteVolume
    from tornado_state import build_warm_core_state

    nx, ny, nz = shape
    sim = MoistAtmosphericFiniteVolume(dict(nx=nx, ny=ny, nz=nz,
        lx_m=2*cfg.domain_radius_m, ly_m=2*cfg.domain_radius_m, lz_m=cfg.z_top_m,
        sounding_csv=str(SOUNDINGS), sounding_utc=utc, moisture=True, ambient_wind=False,
        periodic_horizontal=True, top_boundary='moving_wall', characteristic_boundaries=False,
        les_enabled=False))
    axes = sim.x, sim.y, sim.z
    q = build_warm_core_state(sim, cfg.u_max_ref, cfg.r0_m)
    rho = q[0] if warm else sim.rho_bg3
    hcfg = HyperbolaConfig(z_top_m=cfg.z_top_m, R_pierce_m=cfg.R_pierce_m)
    state = assemble_full_3d_state(cfg, hcfg, *shape, axes=axes)
    u = np.stack([state[f'u{a}_total'] for a in 'xyz'])
    if needles:
        curl = divergence_free_needle_perturbation_3d(*shape, cfg, axes=axes, sigma_m=sigma_m)
        u += state['survival_3d'] * np.stack([curl[f'du_{a}'] for a in 'xyz'])
    grid = MassGrid(shape, sim.spacing)
    raw = rho * u
    mass = grid.project(raw)
    return dict(grid=grid, axes=axes, cfg=cfg, rho=rho, raw=raw, mass=mass,
                p_bg=sim.p_bg3, gravity=sim.config['gravity_m_s2'],
                velocity=mass/rho, X=sim.X, Y=sim.Y, Z=sim.Z, R=state['R'],
                survival=state['survival_3d'], rc=state['cone']['r_c'])
