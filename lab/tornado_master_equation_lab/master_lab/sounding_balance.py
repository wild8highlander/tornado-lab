"""Balance on the (r, z) grid at a given background density, without a retaining force."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

SOUNDINGS = Path(__file__).resolve().parents[3] / 'empirical/data/curated/moore_soundings.csv'


def sounding(z, utc, path=SOUNDINGS):
    """OUN 72357: AGL, Pa, K, kg/kg. No extrapolation beyond the sounding range."""
    fields = ('height_agl_m', 'pressure_hpa', 'temperature_c', 'dewpoint_c', 'mixing_ratio_g_kg')
    with Path(path).open(encoding='utf-8', newline='') as src:
        rows = sorted(tuple(float(row[k]) for k in fields) for row in csv.DictReader(src)
                      if row['station_id'] == '72357' and row['observation_utc'] == utc
                      and all(row[k].strip() for k in fields))
    if len(rows) < 2:
        raise ValueError(f'No OUN profile for {utc}')
    h, *columns = np.asarray(rows).T
    if (not np.isfinite(rows).all() or np.any(np.diff(h) <= 0)
            or min(z) < h[0] or max(z) > h[-1]):
        raise ValueError('Invalid sounding or height outside observed range')
    p, t, td, w = (np.interp(z, h, c) for c in columns)
    p *= 100
    t += 273.15
    td += 273.15
    w *= 0.001
    if np.any((p <= 0) | (td <= 56) | (td > t) | (w < 0)):
        raise ValueError('Invalid thermodynamic profile')
    tv = t * (1 + w / 0.622) / (1 + w)
    # Bolton T_LCL; dry adiabatic decompression up to saturation only.
    tlcl = 56 + 1 / (1 / (td - 56) + np.log(t / td) / 800)
    return {'p_pa': p, 'temperature_k': t, 'dewpoint_k': td, 'mixing_ratio': w,
            'rho': p / (287.05 * tv), 'delta_lcl_pa': p * (1 - (tlcl / t)**(1004 / 287.05))}


def _edges(x):
    n = len(x)
    return sparse.diags([-1 / np.diff(x), 1 / np.diff(x)], [0, 1], shape=(n-1, n))


def project_pressure(r, z, rho, force_r, force_z, control, vertical_weight=2.0):
    """Weighted gradient projection on edges. Outer p'=0, other edges natural."""
    if not np.isfinite(vertical_weight) or vertical_weight <= 0:
        raise ValueError("vertical_weight must be finite and positive")
    nr, nz = len(r), len(z)
    # Dual cell volumes without common 2π. Axis cell is a disk, not zero volume.
    rm = (r[1:] + r[:-1]) / 2
    zm = (z[1:] + z[:-1]) / 2
    area = np.diff(np.r_[0, rm, r[-1]]**2) / 2
    depth = np.diff(np.r_[z[0], zm, z[-1]])
    wr = depth[:, None] * np.diff(r**2)[None, :] / (2 * rho[:, None])
    wz = np.diff(z)[:, None] * area[None, :] / ((rho[1:] + rho[:-1])[:, None] / 2)
    gr = sparse.kron(sparse.eye(nz), _edges(r), format='csr')
    gz = sparse.kron(_edges(z), sparse.eye(nr), format='csr')
    fr = (force_r[:, 1:] + force_r[:, :-1]) / 2
    fz = (force_z[1:] + force_z[:-1]) / 2
    weights = np.r_[wr.ravel(), vertical_weight * wz.ravel()]
    target = np.r_[fr.ravel(), fz.ravel()]
    free = np.arange(nz * nr) % nr != nr - 1
    grad = sparse.vstack([gr, gz], format='csr')[:, free]
    gt_w = grad.T @ sparse.diags(weights)
    solution = np.zeros(nz * nr)
    solution[free] = spsolve((gt_w @ grad).tocsc(), gt_w @ target)
    if not np.isfinite(solution).all():
        raise FloatingPointError('Invalid pressure projection')

    def errors(dp):
        er = (gr @ dp.ravel()).reshape(fr.shape) - fr
        ez = (gz @ dp.ravel()).reshape(fz.shape) - fz
        ar = np.sum(wr * er**2)
        az = np.sum(wz * ez**2)
        norm = np.sum(wr * fr**2) + np.sum(wz * fz**2)
        return {'radial_rms_pa_m': float(np.sqrt(ar / wr.sum())),
                'vertical_rms_pa_m': float(np.sqrt(az / wz.sum())),
                'relative_joint': float(np.sqrt((ar + az) / norm)) if norm else None}

    dp = solution.reshape(nz, nr)
    return dp, {'original': errors(control), 'projected': errors(dp)}


def balance(r, z, ur, ut, uz, control, utc, vertical_weight):
    bg = sounding(z, utc)
    rho = bg['rho'][:, None]

    def advection(u):
        dz, dr = np.gradient(u, z, r, edge_order=2)
        return ur * dr + uz * dz

    swirl = np.divide(ut**2, r, out=np.zeros_like(ut), where=r > 0)
    fr = rho * (swirl - advection(ur))
    fr[:, 0] = 0  # axis symmetry
    fz = -rho * advection(uz)
    dp, metrics = project_pressure(r, z, bg['rho'], fr, fz, control, vertical_weight)
    if np.any(bg['p_pa'][:, None] + dp <= 0):
        raise ValueError('Non-positive absolute pressure')
    # Independent nodal check, not the edge objective used by the solve.
    for name, pressure in [('original', control), ('projected', dp)]:
        pz, pr = np.gradient(pressure, z, r, edge_order=2)
        interior = np.s_[1:-1, 1:-1]
        volume = r[None, :] / rho
        num = np.sum((volume * ((pr-fr)**2 + (pz-fz)**2))[interior])
        den = np.sum((volume * (fr**2 + fz**2))[interior])
        metrics[name]['centred_relative_joint'] = float(np.sqrt(num/den)) if den else None
    # Only the saturated interval connected to the axis counts as funnel.
    excess = -dp - bg['delta_lcl_pa'][:, None]
    radius = np.zeros_like(z)
    for i, profile in enumerate(excess):
        if profile[0] <= 0:
            continue
        j = np.flatnonzero(profile <= 0)[0]
        radius[i] = r[j-1] + (r[j] - r[j-1]) * profile[j-1] / (profile[j-1] - profile[j])
    return {'background': bg, 'delta_p': dp, 'r_funnel': radius, 'metrics': metrics,
            'utc': utc, 'vertical_weight': vertical_weight}
