from pathlib import Path
import json
here = Path(__file__).resolve().parent
pkg = here.parent
out = here / 'results'
SRC = {
    'network': pkg / 'collective' / 'results' / 'network.json',
    'regional': pkg / 'collective' / 'results' / 'regional.json',
    'natural': pkg / 'collective' / 'results' / 'natural.json',
    'sky': pkg / 'sky' / 'results' / 'sky.json',
}

def load(name):
    return json.loads(SRC[name].read_text())
keys='t rows nodes largest largest_patch mean_abs_pa swirl_ms horizontal_s vertical_s'.split()
walls=[[{k:f[k] for k in keys} for f in load(name)['frames']] for name in ('network','regional','natural')]
sky=load('sky')
html=(here/'collective_template.html').read_text().replace('PAYLOAD',json.dumps([walls,sky],separators=(',',':')))
(out/'collective.html').write_text(html)
print('collective.html written')
