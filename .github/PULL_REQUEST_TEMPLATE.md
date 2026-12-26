# Pull request

## Summary

What changes and why (link the issue with `Fixes #...` / `Closes #...`).

## Scope and honest boundaries

- Does this change any numerical claim? If yes, state its new scope/limitations.
- Does this change solver outputs or curated tables? Provide before/after values.

## Checklist

- [ ] Tests added or updated; full matrix passes locally:
      ```bash
      (cd lab &&                 PYTHONPATH=. python -m pytest tests -q)
      (cd legacy/lab-snapshot && python -m unittest discover -s tests -v)
      (cd research &&            python -m unittest test_phi_model -v)
      (cd empirical &&           python -m unittest discover -s tests -v)
      ```
- [ ] New results are produced by a committed script (deterministic seeds).
- [ ] Raw data untouched; derived data went to `empirical/data/curated/`.
- [ ] Manifests updated for any new download (URL, time, SHA-256).
- [ ] Non-comparable pairings remain marked `comparable=false`.
- [ ] Docs/README sections affected by the change are updated.
