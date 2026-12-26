"""Unseeded resolved-velocity experiment. Threshold sweep reuses identical velocity snapshots."""
import json
import base64
import os
from pathlib import Path
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
ROOT = Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import numpy as np
from master_lab.dynamic_funnel import simulate
from master_lab.resolved_needles import Tracker, invariants


def run(shape=(40,40,24), radius=200., dt=.075, maps=False):
    trackers = [Tracker(q) for q in (.00075,.001,.00125,.002)]
    samples = []

    def observe(s, frame):
        t = frame['time_s']
        if abs(t/.3-round(t/.3)) > 1e-7:
            return
        fields = invariants(s['velocity'],s['grid'].spacing)
        for tr in trackers:
            tr.observe(fields,s['axes'],t)
        samples.append(dict(time_s=t,div_max=frame['div_max'],
                            rc_m=frame['rc_m'],w_max_ms=frame['w_max_ms'],
                            omega_max_s1=float(np.linalg.norm(fields[1],axis=0).max()),
                            objects=trackers[1].frames[-1]['objects']))
        if maps:
            # Quantised slice for the viewer only. Detection always uses 3-D floats.
            q30 = fields[0][:,:,1].T[::-1]
            pixels = np.rint(7.5*(1+np.clip(q30/.004,-1,1))).astype('uint8')
            samples[-1]['q30'] = base64.b64encode(((pixels[:,::2]<<4) | pixels[:,1::2]).tobytes()).decode()
            samples[-1]['objects_by_q'] = [tr.frames[-1]['objects'] for tr in trackers]
    simulate(needles='resolved',shape=shape,domain_radius_m=radius,dt=dt,
             steps=round(15/dt), observer=observe)
    return dict(shape=shape, radius_m=radius,dt_s=dt, frames=samples,
                mode='resolved', utc='2013-05-20T12:00:00Z',
                thresholds=[tr.report() for tr in trackers])


def save(result):
    (HERE/'results/resolved_needles.json').write_text(json.dumps(result,allow_nan=False)+'\n')
    wide = result['wide']
    view = dict(q=[t['threshold_s2'] for t in wide['thresholds']],
                frames=[[f['q30'],f['objects_by_q']] for f in wide['frames']],
                counts={k:[t['counts'] for t in v['thresholds']] for k,v in result.items()})
    template = (HERE/'needles_template.html').read_text(encoding='utf-8')
    (HERE/'results/resolved_needles.html').write_text(
        template.replace('/*DATA*/',json.dumps(view,separators=(',',':'))), encoding='utf-8')


if __name__ == '__main__':
    result = {}
    for name,args in [('base',{}),('wide',dict(shape=(60,60,24), radius=300.,maps=True)),
                      ('wide_z',dict(shape=(60,60,48),radius=300.,dt=.05)),
                      ('fine',dict(shape=(48,48,32),dt=.05)),('half_dt',dict(dt=.0375))]:
        result[name] = run(**args)
        print(name,[(t['peak_count'],len(t['tracks'])) for t in result[name]['thresholds']],flush=True)
        print(result[name]['thresholds'][1]['tracks'][:4],flush=True)
    save(result)
