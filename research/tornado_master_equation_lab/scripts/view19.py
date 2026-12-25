from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
out=root/'results'
def load(name):
    return json.loads((out/(name+'19.json')).read_text())
keys='t rows nodes largest largest_patch mean_abs_pa swirl_ms horizontal_s vertical_s'.split()
walls=[[{k:f[k] for k in keys} for f in load(name)['frames']] for name in ('network','regional','natural')]
sky=load('sky')
html=(root/'scripts/collective.html').read_text().replace('PAYLOAD',json.dumps([walls,sky],separators=(',',':')))
(out/'collective19.html').write_text(html)
