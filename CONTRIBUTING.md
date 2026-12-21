# Contributing to Tornado Lab

Thank you for your interest in improving this research workspace. This
project has one overriding convention: **honest boundaries first**. Every
numerical result is labelled by what it does and does not validate, and this
must stay true in every contribution.

## Ground rules

1. **No overclaiming.** This repository is a research prototype. Contributions
   must not present scheme-level checks as tornado validation, or descriptive
   statistics as physics. If your change adds a numerical claim, it must state
   its own scope and limitations (see `lab/MODEL_SCOPE.md` for the tone).
2. **Reproducibility or it did not happen.** Any new result table, figure or
   JSON protocol must be produced by a committed script with fixed seeds and
   defaults. Prefer deterministic outputs committed under `results/` or
   `data/`.
3. **Tests travel with code.** Every solver feature, bug fix or curation step
   comes with unit tests. Current suites:
   - `lab/tests/` (43 tests: solver, Boussinesq, compressible, finite volume;
     run with **pytest** — part of the suite is pytest-style);
   - `legacy/lab-snapshot/tests/` (historical snapshot, kept green);
   - `research/test_phi_model.py` (8 tests);
   - `empirical/tests/` (catalog + Moore sample regression checks).
4. **Data hygiene.** Raw sources live in `empirical/data/raw/` and are never
   edited by curation logic; derived tables go to `empirical/data/curated/`.
   New downloads must record URL, acquisition time and SHA-256 in the
   manifests.
5. **Non-comparable stays non-comparable.** Model–observation pairings are
   marked `comparable=false` in `comparison_manifest.json`. A pairing may only
   change status together with a documented coordinate transform, forward
   operator or calibration — and a written rationale in the relevant report.

## Development setup

```bash
git clone https://github.com/wild8highlander/tornado-lab.git
cd tornado-lab
python -m pip install -r lab/requirements.txt -r empirical/requirements.txt
```

Run the full test matrix (mirrors CI):

```bash
(cd lab &&                 PYTHONPATH=. python -m pytest tests -q)
(cd legacy/lab-snapshot && python -m unittest discover -s tests -v)
(cd research &&            python -m unittest test_phi_model -v)
(cd empirical &&           python -m unittest discover -s tests -v)
```

## Submitting changes

1. Open an issue (bug report, numerical result, or data proposal) before
   large changes.
2. Fork, create a feature branch (`feat/...`, `fix/...`, `data/...`).
3. Keep commits focused; explain *why*, not only *what*.
4. Open a pull request using the template; include before/after numbers for
   any change that affects solver outputs or curated tables.
5. Update the relevant README/report sections when behaviour or scope changes.

## Reporting issues

- **Bug reports**: minimal reproducer, environment (Python/NumPy versions),
  expected vs actual behaviour.
- **Numerical issues**: cite the committed protocol file and the parameters
  that reproduce the divergence.
- **Data proposals**: source URL, license/terms, and which indicator or table
  it would extend.

## Style

Python: standard library + NumPy; no heavyweight frameworks in `lab/` (the web
UI deliberately has zero CDN/React dependencies). Keep docstrings explicit
about units, conventions and limitations — the existing code sets the tone.
