import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from master_lab.sky import experiment,THETA_B_RAD

CASES=dict(base=dict(fraction=0.),straight=dict(angle=0.),b={},negative=dict(angle=-THETA_B_RAD),
           head=dict(offset=0.),head_off=dict(offset=0.,fraction=0.),mirror=dict(offset=-30.),
           half=dict(dt=.05,steps=360),fine=dict(shape=(36,36,24)),
           fine_off=dict(shape=(36,36,24),fraction=0.))
if __name__=='__main__':
    results={}
    for key,kw in CASES.items():
        a=results[key]=experiment(**kw)
        print(key,a['balance'],a['returned_j'],a['frames'][-1]['high'],a['frames'][-1]['low'],flush=True)
        (HERE/'results/sky.json').write_text(json.dumps(results,allow_nan=False))
