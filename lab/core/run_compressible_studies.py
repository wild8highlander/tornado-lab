"""Reproducible stage-3 DNS/LES and resolution/time-step studies."""
import csv, json
from pathlib import Path
from core.compressible import run_dns_les_pair, run_resolution_study, run_timestep_study

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"; DATA.mkdir(exist_ok=True)
base={"dt":2e-4,"steps":10,"reynolds":400.0,"prandtl":0.71,"gamma":1.4,"rho_stratification":0.05,"gravity_z":-0.1,"radial_inflow":0.04,"updraft":0.12}
results={
 "dns_les_pair":run_dns_les_pair({**base,"grid":16},final_time=0.002),
 "resolution":run_resolution_study(base,grids=(8,16,24,32),final_time=0.002),
 "timestep":run_timestep_study({**base,"grid":16},dts=(2e-4,1e-4,5e-5),final_time=0.002),
}
(DATA/"compressible_stage3_studies.json").write_text(json.dumps(results,indent=2,ensure_ascii=False),encoding="utf8")
with (DATA/"compressible_resolution.csv").open("w",newline="") as f:
 rows=results["resolution"]["results"]
 w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with (DATA/"compressible_timestep.csv").open("w",newline="") as f:
 rows=results["timestep"]["results"]
 w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(json.dumps(results,indent=2,ensure_ascii=False))
