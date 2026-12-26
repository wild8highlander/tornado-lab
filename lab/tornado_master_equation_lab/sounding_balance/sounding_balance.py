"""Controlled pressure comparison: same total wind for all pressure variants."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]  # package root (master_lab)
sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.master_equation import evaluate_si_conical_master


def run():
    cases = []
    for hour in (12, 18):
        utc = f'2013-05-20T{hour}:00:00Z'
        for factor in (1, 2, 4):
            cfg = ControlVector(nr=79*factor+1, nz=63*factor+1)
            case = {'utc': utc, 'nr': cfg.nr, 'nz': cfg.nz}
            for weight in (1, 2):
                model = evaluate_si_conical_master(cfg, sounding_utc=utc, vertical_weight=weight)
                state = model['sounding_balance']
                case['original'] = state['metrics']['original']
                case[f'weight_{weight}'] = dict(state['metrics']['projected'],
                    min_dp_pa=float(state['delta_p'].min()),
                    max_funnel_m=float(state['r_funnel'].max()))
            bg = state['background']
            case['rho_base_top_kg_m3'] = bg['rho'][[0, -1]].tolist()
            case['lcl_drop_range_pa'] = [float(bg['delta_lcl_pa'].min()),
                                         float(bg['delta_lcl_pa'].max())]
            cases.append(case)
    return {'source': 'empirical/data/curated/moore_soundings.csv', 'station': 'OUN 72357',
            'setup': 'ControlVector defaults except nr,nz; no C_hold; fixed wind',
            'scope': 'Steady (r, z) momentum balance on a fixed wind field; the module performs no time integration',
            'vertical_weight_default': 2, 'cases': cases}


if __name__ == '__main__':
    output = Path(__file__).resolve().parent / 'results' / 'sounding_balance.json'  # own results folder
    output.write_text(json.dumps(run(), indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(output)
