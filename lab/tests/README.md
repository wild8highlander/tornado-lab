# lab/tests/ — the core test suite

The only test suite of the repository: every identity of the master equation
and of the corkscrew closure is re-derived here independently of the
protocol writer.

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q     # 33 passed
```

| File | Tests | Covers |
|---|---:|---|
| `test_master_equation.py` | 33 | letter formulas, the corkscrew identities at machine precision, the committed protocols and the letter assembly |

CI runs this suite on Python 3.10 and 3.12 (`.github/workflows/ci.yml`).
