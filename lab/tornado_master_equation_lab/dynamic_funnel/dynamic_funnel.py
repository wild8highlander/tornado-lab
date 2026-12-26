"""Run the two-velocity time loop and regenerate the local, offline viewer."""
import json
import os
from pathlib import Path
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
ROOT = Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import numpy as np
from master_lab.dynamic_funnel import simulate


def summary(run):
    frames = run['frames']
    xyz = np.array([f['xyz_m'] for f in frames])
    phase = np.unwrap(np.arctan2(xyz[:,:,1],xyz[:,:,0]), axis=0)
    last = frames[-1]
    return dict(rc_75_m=last['rc_m'][2], rc_345_m=last['rc_m'][11],
                swirl_75_ms=last['swirl_ms'][2], w_max_ms=last['w_max_ms'],
                rise_m=float(np.mean(xyz[-1,:,2]-xyz[0,:,2])),
                turns=float(np.mean(phase[-1]-phase[0])/(2*np.pi)),
                max_div_kg_m3_s=max(f['div_max'] for f in frames))


def run():
    cases = dict(base=dict(spectrum_every=1), no_needles=dict(needles=False),
                 one_way=dict(loading=0.), heavy=dict(loading=.15), straight=dict(hand=0),
                 half_dt=dict(dt=.05,steps=120), fine_xy=dict(shape=(40,40,16)),
                 fine_xyz=dict(shape=(48,48,24),dt=.05,steps=120))
    data = {}
    for tag, kwargs in cases.items():
        result = simulate(**kwargs)
        result['summary'] = summary(result)
        if tag == 'fine_xyz':
            # Compare at physical heights rather than matching array indices.
            f = result['frames'][-1]
            for key, field, z in [('rc_75_m','rc_m',75), ('rc_345_m','rc_m',345),
                                  ('swirl_75_ms','swirl_ms',75)]:
                result['summary'][key] = float(np.interp(z,result['z_m'],f[field]))
        print(tag,result['summary'],flush=True)
        if tag in ('half_dt','fine_xy','fine_xyz'):
            del result['frames']
        data[tag] = result
    return data


def render(data):
    view = {}
    for k, result in data.items():
        if 'frames' not in result:
            continue
        view[k] = [dict(r=np.round(f['rc_m'],3).tolist(), v=np.round(f['swirl_ms'],3).tolist(),
                        x=f['xyz_m'], w=round(f['w_max_ms'],3),
                        a=f.get('spectrum',{}).get('max_real_s1')) for f in result['frames']]
    html = (HERE/'dynamic_template.html').read_text(encoding='utf-8')
    payload = json.dumps(view, separators=(',',':'),allow_nan=False)
    (HERE/'results/dynamic_funnel.html').write_text(html.replace('/*DATA*/',payload),encoding='utf-8')


if __name__ == '__main__':
    data = run()
    (HERE/'results/dynamic_funnel.json').write_text(json.dumps(data,allow_nan=False)+'\n')
    render(data)
