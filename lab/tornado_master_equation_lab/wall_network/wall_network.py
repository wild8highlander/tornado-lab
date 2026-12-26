"""Fixed-height horizontal traces with vertical interaction tests."""
import json
import base64
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
ROOT=Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from master_lab.wall_network import Model,run

BASE=Model()
CASES={'full':dict(steps=480),'observer':dict(steps=480,model=replace(BASE,feedback=False)),
       'no_b':dict(model=replace(BASE,b=False)),
       'no_screw':dict(model=replace(BASE,screw_gain=0.)),
       'no_mix':dict(steps=480,model=replace(BASE,mixing=0.)),
       'sensitive':dict(steps=480,model=replace(BASE,turn_limit=.125)),
       'fine':dict(shape=(48,48,32),dt=.0375,steps=320,every=8),
       'half':dict(dt=.025,steps=480,every=12),
       'long':dict(steps=960), 'long_off':dict(steps=960,model=replace(BASE,mixing=0.))}


def case(key):
    result=run(**CASES[key])
    print(key,result['site_samples'],result['first_match_twist_s'],result['work_j'].get('mixing'),flush=True)
    return key,result


def save(data):
    for key,d in data.items():
        z=np.asarray(d['z_m'])
        for f in d['frames']:
            if key!='full':
                f.pop('markers',None)
            deficit=np.asarray(f['deficit_pa'])[(z>=40)&(z<=200)]
            f['mean_abs_deficit_pa']=float(np.mean(abs(deficit)))
    (HERE/'results/wall_network.json').write_text(json.dumps(data,allow_nan=False)+'\n')

    view={}
    for key,d in data.items():
        if key.startswith('long'):
            continue
        view[key]=[[round(f[k],5) for k in ('t','pressure_pa','swirl_ms','up_kg_s','mean_gap_pa',
                    'max_turns','positive','negative','mix_sites','loaded','twisted','matched')]
                   for f in d['frames'][::2]]
    markers=[]
    for f in data['full']['frames'][::2]:
        angles,masks=map(np.asarray,f['markers'])
        packed=(np.rint(angles*2047/(2*np.pi)).astype(int)*32+masks).astype('<u2')
        markers.append([[round(v,2) for v in f['rc_m']],base64.b64encode(packed.tobytes()).decode()])
    series=[[round(f[k],4) for k in ('t','pressure_pa','mean_abs_deficit_pa','swirl_ms','max_turns')]
            for f in data['long']['frames'][::2]]
    payload=json.dumps([view,markers,data['full']['z_m'],series],separators=(',',':'),allow_nan=False)
    template=(HERE/'wall_template.html').read_text(encoding='utf-8')
    (HERE/'results/wall_network.html').write_text(template.replace('/*DATA*/',payload),encoding='utf-8')


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        save(dict(pool.map(case,CASES)))
