# newton_audit.py — the three Newton laws on the 6N coupled matrix

Audits momentum conservation, action–reaction pairing and the recoil bookkeeping on the coupled trunk–particle 6N matrix.

## What it computes

- first law: force balance of the held state
- second law: F = ma of the coupled system
- third law: particle-reaction pairing on the 6N matrix
- figure 08 and the Newton audit protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 newton_audit/newton_audit.py
```

## Committed results

`results/newton_audit_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
