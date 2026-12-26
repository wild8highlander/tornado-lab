import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]  # package root (master_lab)
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from master_lab.connectivity import Collective,Regional
from master_lab.wall_network import run,Model

if __name__=='__main__':
    for name,on in [('network',True),('natural',False),('regional',True)]:
        if len(sys.argv)>1 and name not in sys.argv[1:]:
            continue
        data=run(steps=960,wall_class=Regional if name=='regional' else Collective,model=Model(feedback=on))
        (HERE/'results'/f'{name}.json').write_text(json.dumps(data,allow_nan=False))
        print(name,data['site_samples'],data['relative_balance'],flush=True)
