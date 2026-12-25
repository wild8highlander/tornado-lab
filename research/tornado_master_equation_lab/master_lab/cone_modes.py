"""v13: frozen linearised anelastic NS modes in separate stepped 3D domains."""
import numpy as np
from scipy import linalg, sparse

from .lattice_operator_3d import build_lattice_operator_3d
from .screw import screw_pair


def cone_modes(s, radius_factor=2., nu=18., loading=.05, handedness=1, seconds=2.):
    """Zero exterior perturbations. Galerkin projection in kinetic-energy norm.

    Air has a mass constraint; particles are pressureless. The base state is
    prescribed (not a steady solution). Dense diagonalisation for small grids.
    """
    if not (0 < loading < np.inf and 0 < radius_factor < np.inf and 0 <= nu < np.inf and 0 <= seconds < np.inf):
        raise ValueError('Invalid modal parameters')
    mask = s['R'] < radius_factor*s['rc']
    for axis in range(3):
        np.moveaxis(mask, axis, 0)[[0, -1]] = False
    n = int(mask.sum())
    if not 1 <= n <= 400:
        raise ValueError('Use 1..400 interior nodes for the dense modal audit')
    cols = np.flatnonzero(np.tile(mask.ravel(), 3))
    air = s['velocity']
    debris = s.get("debris")
    if debris is None:
        debris = air * np.array([.85, .85, .75])[:, None, None, None]

    def block(u, diffusivity, f):
        a = build_lattice_operator_3d(*u, *s['axes'], nu_eff=diffusivity,
                                        coriolis_f=f, needle_damping_s1=0.)
        return a[cols][:, cols]

    base = sparse.block_diag([block(air, nu, s['cfg'].coriolis_f), block(debris, 6., 0.)])
    both = np.r_[cols, cols+air.size]
    pair = screw_pair(s, handedness, loading)[both][:, both]
    # y = sqrt(m) delta_u. D sqrt(rho) y_air = 0 even just outside the mask.
    root = np.sqrt(np.tile(s['rho'][mask], 3))
    constraint = s['grid'].matrix()[:, cols] @ sparse.diags(root)
    constraint = constraint[constraint.getnnz(axis=1) > 0].toarray()
    q = linalg.null_space(constraint)
    if not q.shape[1]:
        raise ValueError('No constrained air modes: refine the grid')
    basis = linalg.block_diag(q, np.eye(3*n))
    weight = np.r_[root, np.sqrt(loading)*root]
    a = basis.T @ (weight[:, None]*((base+pair) @ (basis/weight[:, None])))
    values, vec = linalg.eig(a)
    lead = np.argmax(values.real)
    v = vec[:, lead]
    air_mode = q @ v[:q.shape[1]]
    return dict(active_nodes=n, constrained_air_dim=q.shape[1], dim=len(values),
                growing=int(np.sum(values.real > 1e-9)), decaying=int(np.sum(values.real < -1e-9)),
                max_real_s1=float(values.real[lead]), min_real_s1=float(values.real.min()),
                lead_imag_s1=float(abs(values.imag[lead])), air_energy_share=float(np.vdot(air_mode, air_mode).real),
                eigen_residual_s1=float(np.linalg.norm(a @ v-values[lead]*v)),
                mass_constraint_max=float(np.max(abs(constraint @ q))),
                horizon_s=seconds, lead_amplitude_factor=float(np.exp(seconds*values.real[lead])))
