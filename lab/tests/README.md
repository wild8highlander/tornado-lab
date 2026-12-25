# lab/tests/ — the core test suite

Only the tests of the master formula live here — per the restructuring
decision, suites of the frozen tasks (legacy ensemble, research packages,
empirical layer) were removed.

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q     # 33 passed
```

| File | Tests | Covers |
|---|---:|---|
| `test_master_equation.py` | 12 | 20-letter alphabet, three record forms, letter checks against the anchor protocols, byte-identical protocol rewrite |
| `test_two_cylinder.py` | 21 | Unified five-object principle, 17 corkscrew identities at machine precision, protocol round-trip |

CI runs this suite on Python 3.10 and 3.12 (`.github/workflows/ci.yml`).
