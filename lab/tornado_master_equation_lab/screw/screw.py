"""Generate the controlled experiment sweep and the offline trajectory viewer."""
import json
import os
from pathlib import Path
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
ROOT = Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import numpy as np
from master_lab.mass_flow import flow, ControlVector, UTC
from master_lab.screw import angular, exchange, track
from master_lab.cone_modes import cone_modes


def rms(x):
    return float(np.sqrt(np.mean(x**2)))


def run():
    report = {'utc': UTC, 'grid': [32]*3, 'config': 'ControlVector defaults except the cone-mode sweep',
              'sigma_m':45, 'start_z_m':60, 'mass_flux': {}, 'tracking': {}, 'exchange': {}, 'cone_modes': []}
    paths = {}
    for warm, needles, tag in [(False, True, 'background'), (True, False, 'off'), (True, True, 'on')]:
        s = flow(needles=needles, warm=warm)
        g, m = s['grid'], s['mass']
        report['mass_flux'][tag] = dict(warm=warm, needles=needles,
            raw_rms_kg_m3_s=rms(g.div(s['raw'])), corrected_rms_kg_m3_s=rms(g.div(m)),
            correction_fraction=rms(m-s['raw'])/rms(s['raw']),
            max_w_ms=float(s['velocity'][2].max()),
            upward_mid_kg_s=float(np.maximum(m[2, :, :, 15:17].mean(axis=2), 0).sum()*np.prod(g.spacing[:2])))
        if not warm:
            bg = m
            continue
        if not needles:
            off = m
        else:
            report['mass_flux']['needle_delta_mass_flux_rms_kg_m2_s'] = rms(m-off)
            report['mass_flux']['trunk_delta_mass_flux_rms_kg_m2_s'] = rms(m-bg)
        t = track(s)
        valid = t['valid']
        turns, rise = t['turns'][valid], t['rise'][valid]
        climbing = (rise > 0) & (abs(turns) > 0.1)
        delta = (t['ell']-angular(s, s['velocity'])) / s['R']
        report['tracking'][tag] = dict(seconds=12, dt_s=t['dt'], cfl=t['cfl'],
            angular_momentum_relative_drift=t['drift'], valid=int(valid.sum()),
            mean_turns=float(turns.mean()), mean_rise_m=float(rise.mean()),
            mean_pitch_m_per_turn=float((rise[climbing]/turns[climbing]).mean()) if climbing.any() else None,
            min_delta_swirl_ms=float(delta.min()), max_delta_swirl_ms=float(delta.max()))
        paths[tag] = t['paths'][:, valid].round(4).tolist()
    report['ladder'] = []
    for n in (32, 40, 48):
        for enabled in (False, True):
            result = track(flow(shape=(n,)*3, needles=enabled))
            report['ladder'].append(dict(n=n, needles=enabled, rise_m=float(result['rise'].mean()),
                                         turns=float(result['turns'].mean())))
    core = s['R'] < s['rc']
    report['exchange']['parameters'] = dict(seconds=2, loading=.05, tau_s=3, pitch_deg=30)
    for h in (-1, 0, 1):
        x = exchange(s, h)
        report['exchange'][str(h)] = dict(momentum_error_kg_m2_s=x['momentum_error'],
            energy_ratio=x['energy_ratio'],
            core_mean_delta_w_air_ms=float(x['delta_air'][2][core].mean()),
            core_mean_delta_w_particle_ms=float(x['delta_debris'][2][core].mean()),
            core_mean_delta_L_air_m2_s=float(angular(s, x['delta_air'])[core].mean()))
    report['modal_setup'] = dict(grid=[12,12,10], z_top_m=300, domain_radius_m=180,
        radius_factor=1.6, nu_particle_m2_s=6, scope='stepped Dirichlet mask on a fixed modal setup')
    for mode in ('cylinder', 'linear', 'smooth_tanh'):
        cfg = ControlVector(cone_mode=mode, z_top_m=300, domain_radius_m=180)
        for needles in (False, True):
            state = flow(cfg, shape=(12,12,10), needles=needles)
            for nu in (6.,18.):
                report['cone_modes'].append(dict(mode=mode, needles=needles, nu_air_m2_s=nu,
                                          **cone_modes(state, 1.6, nu=nu)))
    return report, paths


if __name__ == '__main__':
    report, paths = run()
    out = HERE/'results'
    (out/'screw_protocol.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    template = (HERE/'paths_template.html').read_text(encoding='utf-8')
    payload = json.dumps([paths,report['tracking']], allow_nan=False, separators=(',', ':'))
    (out/'screw_paths.html').write_text(template.replace('/*DATA*/', payload), encoding='utf-8')
