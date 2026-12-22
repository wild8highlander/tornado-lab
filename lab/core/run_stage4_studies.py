"""Reproducible Stage 4 atmospheric finite-volume studies (SI units)."""
from __future__ import annotations
import json
from pathlib import Path
from core.atmospheric_fv import AtmosphericFiniteVolume

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'data'; OUT.mkdir(exist_ok=True)

# Short common physical time for grid comparison. dt is deliberately below
# the stability limit of the finest grid, and is identical across resolutions.
common_dt=0.012
common_steps=2
results=[]
for n in (48,64):
    sim=AtmosphericFiniteVolume({'nx':n,'ny':n,'nz':n})
    initial=sim.diagnostics()
    for _ in range(common_steps): sim.step_once(common_dt)
    final=sim.diagnostics()
    results.append({'grid':[n,n,n],'spacing_m':list(sim.spacing),'dt_s':common_dt,'steps':common_steps,'final_time_s':sim.time,'cfl_last':sim.cfl_number(common_dt),'initial':initial,'final':final,'relative_mass_change':(final['mass_kg']-initial['mass_kg'])/initial['mass_kg']})
    if n==64:
        sim.export_fields(OUT/'stage4_atmospheric_64_fields.npz')

# Matched DNS/LES comparison: identical initial q and time integration.
dns=AtmosphericFiniteVolume({'nx':48,'ny':48,'nz':48,'les_enabled':False})
les=AtmosphericFiniteVolume({'nx':48,'ny':48,'nz':48,'les_enabled':True})
initial_difference=float(abs(dns.q-les.q).max())
for _ in range(common_steps):
    dns.step_once(common_dt); les.step_once(common_dt)
comparison={'grid':[48,48,48],'dt_s':common_dt,'steps':common_steps,'final_time_s':dns.time,'initial_state_linf_difference':initial_difference,'dns':dns.diagnostics(),'les':les.diagnostics()}

# Resting hydrostatic atmosphere must remain stationary under the discrete
# finite-volume operator (well-balanced base-state correction).
rest=AtmosphericFiniteVolume({'nx':12,'ny':12,'nz':12})
rest.q=rest.q_ambient.copy()
rhs=rest.rhs(rest.q)
well_balanced={'rhs_linf':float(abs(rhs).max()),'mass_rhs_linf':float(abs(rhs[0]).max()),'momentum_rhs_linf':float(abs(rhs[1:4]).max())}

report={'stage':'4','model':'finite-volume compressible ideal-gas atmospheric prototype','units':'SI','reference_state':{'surface_pressure_pa':101325.0,'temperature_k':288.15,'gas_constant_j_kg_k':287.05,'gravity_m_s2':9.80665,'profile':'isothermal hydrostatic; assumed, not observed'},'grid_study':{'common_dt_s':common_dt,'steps':common_steps,'results':results},'dns_les_comparison':comparison,'well_balanced_rest_test':well_balanced,'interpretation':['48^3 and 64^3 runs use the same physical final time and common dt; differences are resolution sensitivity, not proof of convergence','DNS means no SGS closure; neither grid is demonstrated to resolve all turbulent scales','LES uses a simple Smagorinsky eddy-viscosity addition','no empirical wind/thermodynamic profiles are included or fitted','open boundaries are fixed ambient-reservoir approximations, not characteristic non-reflecting boundaries']}
(OUT/'stage4_studies.json').write_text(json.dumps(report,indent=2),encoding='utf8')
print(json.dumps(report,indent=2))
