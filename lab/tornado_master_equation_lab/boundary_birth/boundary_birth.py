"""Run the paired control experiments; no synthetic vortex sites or detector feedback."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import json
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor

ROOT=Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from master_lab.boundary_birth import run

REFINED=dict(shape=(60,60,48),dt=.05,steps=180,sample_every=6)
CASES={'control':dict(z0=0.,contrast=0.),'drag':dict(contrast=0.),
       'thermal':dict(z0=0.),'both':{},'fine_control':dict(REFINED,z0=0.,contrast=0.),
       'fine_both':REFINED, 'half_dt':dict(dt=.0375,steps=240,sample_every=8)}


def experiment(key):
    data=run(**CASES[key])
    last=data['frames'][-1]
    print(key,[t['peak_count'] for t in data['thresholds']],last['shear_rms_s1'],last['w_max_ms'],flush=True)
    return key,data


def save(results):
    path=HERE/'results/boundary_birth.json'
    path.write_text(json.dumps(results,allow_nan=False,indent=1)+'\n')
    view={}
    for key,data in results.items():
        view[key]=[dict(t=round(f['time_s'],3),shear=f['shear_rms_s1'],baro=f['baroclinic_rms_s2'],
                        curl=f['buoyancy_curl_rms_s2'],w=f['w_max_ms'],power=f['ground_power_w'],
                        pi=[[o['pi'] for o in group] for group in f['objects_by_q']])
                   for f in data['frames']]
    template=HERE/'boundary_template.html'
    if template.exists():
        (HERE/'results/boundary_birth.html').write_text(template.read_text().replace(
            '/*DATA*/',json.dumps(view,allow_nan=False,separators=(',',':'))))


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        save(dict(pool.map(experiment,CASES)))
