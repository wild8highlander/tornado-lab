import concurrent.futures
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

# All paths are relative to this script's directory; no hardcoded absolute
# workspace locations. Outputs land in legacy/nsb/nsb-bundle-work/.
HERE = Path(__file__).resolve().parent
ROOT = HERE / 'nsb-bundle-work'
DEST = ROOT / 'source'
D = json.load(open(HERE / 'nsb_tree.json', encoding='utf-8'))
entries=[x for x in D['tree'] if x.get('type')=='blob']

def selected(p):
    if p.startswith(('research_col_smar/monograph/','research_col_smar/reference/',
                    'research_col_smar/reports/','research_col_smar/tools/',
                    'research_col_smar/figures/','research_col_smar/code/')):
        return True
    if 'extra17_phiaudit' in p:
        return True
    if any(t in p for t in ('lab_A96','lab_B96','lab_A112','lab_bfamily_96',
                            'lab_spectra_96','main96','matrix112','smoke48')):
        return True
    return p in {
        'research_col_smar/README.md','research_col_smar/results/README.md',
        'research_col_smar/results/results/README.md','LICENSE.md','LICENSE.ru.md',
        'NOTICE.md','CITATION.cff'
    }

items=[x for x in entries if selected(x['path'])]
print('selected',len(items),'files',sum(x.get('size',0) for x in items)/2**20,'MiB',flush=True)

def fetch(x):
    rel=x['path']; out=DEST/rel
    out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists() and out.stat().st_size==x.get('size',0):
        return rel,'cached',out.stat().st_size
    url='https://raw.githubusercontent.com/wild8highlander/navier-stokes-b/main/'+urllib.parse.quote(rel)
    last=None
    for attempt in range(3):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'Arena-agent'})
            with urllib.request.urlopen(req,timeout=90) as r:
                data=r.read()
            out.write_bytes(data)
            return rel,'ok',len(data)
        except Exception as e:
            last=e; time.sleep(1+attempt)
    return rel,'ERROR '+repr(last),0

results=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
    for i,res in enumerate(pool.map(fetch,items),1):
        results.append(res)
        if i%25==0 or res[1].startswith('ERROR'):
            print(i,'/',len(items),res,flush=True)
errors=[r for r in results if r[1].startswith('ERROR')]
(ROOT/'download_report.json').write_text(json.dumps({'items':results,'errors':errors},indent=2),encoding='utf-8')
print('done; errors',len(errors),flush=True)
if errors: raise SystemExit(1)
