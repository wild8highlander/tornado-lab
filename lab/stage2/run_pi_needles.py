"""Stage-2 section 2.7 driver: Π-needle antenna certificate.

Runs the deterministic identity suite of `stage2.pi_needles` and writes

    lab/stage2/data/stage9_pi_antenna.json
    lab/stage2/docs/STAGE2_PI_NEEDLES_RU.md

Usage (from ``lab/``): ``python stage2/run_pi_needles.py``
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

_LAB = Path(__file__).resolve().parents[1]
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from stage2.pi_needles import build_report, format_markdown  # noqa: E402


def main() -> None:
    report = build_report()
    data = _LAB / "stage2" / "data"
    data.mkdir(parents=True, exist_ok=True)
    json_path = data / "stage9_pi_antenna.json"
    md_path = _LAB / "stage2" / "docs" / "STAGE2_PI_NEEDLES_RU.md"
    json_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    md_path.write_text(format_markdown(report), encoding="utf-8")
    scales = report["scales"]
    print(f"wrote {json_path}")
    print(f"wrote {md_path}")
    print(
        f"gamma={scales['gamma_s']:.6e} 1/s  tau={scales['tau_s']:.2f} s  "
        f"survival={scales['survival_over_moore']:.4f}  "
        f"length={scales['needle_length_m']:.3f} m"
    )


if __name__ == "__main__":
    main()
