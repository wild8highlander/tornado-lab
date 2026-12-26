# Pull request

## Summary

What changes and why (link the issue with `Fixes #...` / `Closes #...`).

## Scope

- Does this change any numerical claim? If yes, state the new values.
- Does this change solver outputs or curated tables? Provide before/after values.

## Checklist

- [ ] Tests added or updated; the core suite passes locally:
      ```bash
      (cd lab && PYTHONPATH=. python -m pytest tests -q)
      ```
- [ ] New results are produced by a committed script (deterministic seeds).
- [ ] Raw data untouched; derived data went to `empirical/data/curated/`.
- [ ] Manifests updated for any new download (URL, time, SHA-256).
- [ ] Non-comparable pairings remain marked `comparable=false`.
- [ ] Docs/README sections affected by the change are updated.
