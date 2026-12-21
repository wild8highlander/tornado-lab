"""Stage 6 unified laboratory package.

This folder is the research workspace for the Stage-6 program
(docs/ROADMAP.md): wiring the verified SI atmospheric solver to the
repository's own observational corpus.  It contains no new physics
formulas - every operator it uses already exists in ``lab/solver.py``,
``lab/boussinesq.py``, ``lab/compressible.py`` or ``lab/atmospheric_fv.py``.

Modules
-------
- ``sounding``        thin access layer to the observed OUN 72357 profiles.
- ``radar_reference`` observed KTLX/SPC reference quantities (the empirical
                      half of the comparability protocol).
- ``run_unified_moore`` the end-to-end experiment driver: cross-branch
                      invariants, the sounding-initialized Moore case with
                      optional Coriolis, and the model-radar pair protocol.

Every committed JSON protocol in ``lab/data/stage6_unified_*.json`` is
produced by ``run_unified_moore.py``; the report is
``STAGE6_UNIFIED_REPORT.md`` next to this file.
"""
