# lab/data/ — anchor protocols of the master equation

Immutable experimental records. Every file here is reproduced **byte-identically**
by `python -m lab.master_equation` (same serializer, same values, no
run-to-run drift). The ensemble protocols verified against these anchors live
in the owning `tasks/<code>/results/` folders (see
[`../../tasks/README.md`](../../tasks/README.md)).

| File | Written by | Contents |
|---|---|---|
| `two_cylinder_corkscrew.json` | `python -m lab.master_equation` | corkscrew protocol: unified five-object principle, 17 closed-form identities, `verification.all_ok = true` |
| `master_equation_assembly.json` | `python -m lab.master_equation` | master-equation assembly: 20-letter alphabet, record forms, letter checks, `all_ok = true` |
| `tornado_state.json` | `tasks/tornado_state/` | balanced tornado states on the lattice — anchor for the design-identity checks |
| `vortex_core.json` | `tasks/vortex_core_stability/` | core modal rates — anchor for the sigma_m check |
| `pi_antenna.json` | `tasks/pi_needles/` | pi-needle stabilizer certificate gamma — anchor for the gamma check |
| `radial_fit.json` | `tasks/radial_fit/` | Doppler radial-profile fit, cyclostrophic Delta p, R_funnel — anchor for the profile check |
| `experiment.json` | `tasks/solver/` | spectral-core Phase-Gyre run — anchor for the Btheta numerical-trace check |

Generated Markdown report companions of the ensemble blocks (e.g.
`pi_antenna_report.md`) live with their producers in the owning
`tasks/<code>/results/` folders.

Verify the seal: `sha256sum -c SHA256SUMS.txt` from the repository root.
