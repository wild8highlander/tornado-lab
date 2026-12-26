# lab/data/ — anchor protocols of the master equation

Immutable experimental records. Every file here is reproduced **byte-identically**
by a committed CLI (`python -m lab.two_cylinder`, `python -m lab.master_equation`):
same serializer, same values, no run-to-run drift. Nothing else is stored in
this folder — the rest of the ensemble's committed protocols live in
the owning `tasks/<code>/results/` folders (see [`../../tasks/README.md`](../../tasks/README.md)).

| File | Written by | Contents |
|---|---|---|
| `two_cylinder_corkscrew.json` | `python -m lab.two_cylinder` | Corkscrew 2.12 protocol: unified five-object principle, 17 closed-form identities (χ, cotβ, Fresnel–Serret, L_helix, n_res, Burgers–Rott, φ-ladder), `verification.all_ok = true` |
| `master_equation_assembly.json` | `python -m lab.master_equation` | Master-equation assembly: 20-letter alphabet, three record forms, 12 check groups, `all_ok = true` |
| `tornado_state.json` | frozen block `tornado_state` (2.6) | Balanced tornado states on the lattice — anchor for the design-identity checks (b) |
| `vortex_core.json` | frozen block `vortex_core` (2.8) | Core modal speeds — anchor for checks (c) |
| `pi_antenna.json` | frozen block `pi_needles` (2.7) | Π-needle stabilizer certificate γ — anchor for checks (d) |
| `radial_fit.json` | frozen block `radial_fit` | Doppler radial-profile fit, cyclostrophic Δp, R_funnel — anchor for checks (e) |
| `experiment.json` | frozen block `gyre_experiment` | Spectral-core Phase-Gyre run — anchor for the Bθ numerical-trace check (f) |

Generated Markdown report companions of the legacy blocks (e.g.
`pi_antenna_report.md`) live with their producers in
the owning `tasks/<code>/results/` folders (see [`../../tasks/README.md`](../../tasks/README.md)) and are
gitignored there.

Verify the seal: `sha256sum -c SHA256SUMS.txt` from the repository root.
