"""Solver results -> public/*.json.  usage: python3 scripts/export.py <results dir>"""
import json, pathlib, sys
res, out = pathlib.Path(sys.argv[1]), pathlib.Path(__file__).resolve().parents[1]/'public'
r = lambda a: [round(x, 2) for x in a]
load = lambda n: json.loads(next(res.glob(f'{n}*.json')).read_text())
save = lambda n, o: (out/f'{n}.json').write_text(json.dumps(o, separators=(',', ':')))
for n in ('network', 'natural'):
    d = load(n)
    save(n, {'z': r(d['z_m']), 'step': d['frames'][1]['t'], 'f': [
        {'rc': r(f['rc_m']), 'v': r(f['peak_ms']), 'dp': r(f['deficit_pa']), 'rows': f['rows'] if n == 'network' else [],
         's': [f[k] for k in ('nodes', 'components', 'largest', 'mean_gap_pa', 'ke_j')]} for f in d['frames']]})
s = load('sky')
save('sky', {'z': r(s['b']['z']), **{k: [{'t': f['t'], 'g': r(f['gamma'])} for f in s[k]['frames']] for k in ('b', 'base')}})
