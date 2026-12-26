"""Resolved-cascade comparison and offline plots. Run from the repository root."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from master_lab.cascade import run, UTC
import numpy as np

FINE=dict(shape=(48,48,32),dt=.0375,steps=240,every=8)
BASE=dict(steps=180)
CASES=dict(les=BASE,fixed=dict(BASE,fixed=18.),cold_off=dict(BASE,contrast=0.),
           fine=FINE,fine_fixed=dict(FINE,fixed=18.),fine_off=dict(FINE,contrast=0.),
           cs16=dict(BASE,cs=.16),half=dict(dt=.025,steps=360,every=12),
           uniform=dict(BASE,focus=0.),high=dict(shape=(60,60,48),dt=.025,steps=360,every=12))


def summarize(d):
    frames=d['frames']
    times=[f['t'] for f in frames]
    def average(a):
        return float(sum((x+y)/2*(t2-t1) for x,y,t1,t2 in zip(a,a[1:],times,times[1:]))/times[-1])
    means={}
    for zone in frames[0]['zones']:
        rows=[f['zones'][zone] for f in frames]
        means[zone]={k:average([f[k] for f in rows]) for k in rows[0] if k!='transfer_w_m3'}
        for scale in ('20','40'):
            means[zone]['transfer_'+scale]=average([f['transfer_w_m3'][scale] for f in rows])
    by_q=[]
    for i,tr in enumerate(d['thresholds']):
        obs=[o for f in frames for o in f['objects'][i]]
        values=[o['pi'] for o in obs]
        angles=[]
        for obj in obs:
            line=np.asarray(obj['spine_m'])
            dx,dy,dz=line[-1]-line[0]
            if np.linalg.norm([dx,dy,dz])>0:
                angles.append(float(np.degrees(np.arctan2(abs(dz),np.hypot(dx,dy)))))
        by_q.append(dict(median_elevation_deg=float(np.median(angles)) if angles else None,
                         median_width_cells=float(np.median([o['width_in_max_cells'] for o in obs])) if obs else None,
                         mean_local_power_w={k:float(np.mean([o['work_w'][k] for o in obs])) for k in obs[0]['work_w']} if obs else None,
                         wall_hits=sum(min(o['min_wall_cells'])<=1 for o in obs),
                         q=tr['threshold_s2'],observations=len(obs),tracks=len(tr['tracks']),
                         away_and_resolved=sum(min(o['min_wall_cells'])>1 and o['width_in_max_cells']>=3 for o in obs),
                         above_one=sum(v>1 for v in values),
                         pi_min_q25_median_q75_max=np.percentile(values,[0,25,50,75,100]).tolist() if obs else None))
    return dict(means=means,by_q=by_q,relative_closure=abs(d['balance_error_j'])/frames[0]['ke_j'],
                max_div=max(f['max_div'] for f in frames))


def case(key):
    d=run(**CASES[key]);d['summary']=summarize(d)
    print(key, [x['observations'] for x in d['summary']['by_q']],d['summary']['relative_closure'],flush=True)
    return key,d


def save(results):
    for d in results.values():
        d['summary']=summarize(d)
    path=HERE/'results/cascade.json'
    path.write_text(json.dumps(dict(utc=UTC,cases=results),allow_nan=False)+'\n')
    template=HERE/'cascade_template.html'
    if template.exists():
        view={}
        for key,d in results.items():
            view[key]=dict(summary=d['summary'],work=d['work_j'],rk=d['rk_defect_j'],counts=[r['counts'] for r in d['thresholds']],e0=d['frames'][0]['ke_j'],e1=d['frames'][-1]['ke_j'],
                           series=[[f['t'],*[round(f['zones'][z][m],10) for z in ('interface','ground','core')
                                    for m in ('tilt_z_enstrophy_s3','stretch_z_enstrophy_s3','buoy_h_enstrophy_s3','nu_mean')]] for f in d['frames']])
        (HERE/'results/cascade.html').write_text(template.read_text().replace('/*DATA*/',json.dumps(view,separators=(',',':'))))


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        save(dict(pool.map(case,CASES)))
