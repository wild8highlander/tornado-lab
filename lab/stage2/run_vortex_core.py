"""Stage-2 section 2.8 driver: vortex-core stability certificate.

Runs the reduced-order experiment of `stage2.vortex_core_stability`
(Rayleigh-sign diagnostics for the Rankine and Lamb-Oseen base vortices and
the declared modal-closure scenarios) plus the reproducible common-damping
sweep, and writes

    lab/stage2/data/stage11_vortex_core.json
    lab/stage2/data/stage11_vortex_core_sweep.json
    lab/stage2/docs/STAGE2_VORTEX_CORE.md

Usage (from ``lab/``): ``python stage2/run_vortex_core.py``
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

_LAB = Path(__file__).resolve().parents[1]
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from stage2.vortex_core_stability import (  # noqa: E402
    ModalParameters,
    modal_growth_rates,
    run_experiment,
)


SCOPE_NOTE = (
    "Stage-2 section 2.8. Reduced-order sensitivity harness: the modal "
    "closure sigma_m = g0 - nu(k^2+m^2) - d_m + cross_m is a declared "
    "experiment parameterization. The structure coefficients (needles, "
    "rings, helical ties, azimuthal fasteners) are hypotheses, not derived "
    "forces; the scenario ranking is not evidence that these structures "
    "stabilize real tornadoes. Not DNS, not a linearized Navier-Stokes "
    "eigenvalue solver, not coupled to the Stage-1 atmospheric FV solver. "
    "The suggested next step (linearized Euler/NS eigenproblem validated "
    "against published Rankine/Lamb-Oseen benchmarks) is roadmap T-track "
    "work; the 2.2 lattice Jacobian is the discretization where it lands."
)


def main() -> None:
    data = _LAB / "stage2" / "data"
    data.mkdir(parents=True, exist_ok=True)
    out = run_experiment()
    out["scope_note"] = SCOPE_NOTE
    sweep = []
    for d in np.linspace(0, 0.25, 26):
        p = ModalParameters(base_growth=0.16, viscosity=0.012, needle_damping=float(d),
                            ring_damping=float(d), helix_damping=float(d),
                            azimuthal_fastener_damping=float(d))
        rates = modal_growth_rates(range(6), p)
        sweep.append({"common_damping": float(d),
                      "max_growth": float(max(rates.values()))})
    json_path = data / "stage11_vortex_core.json"
    sweep_path = data / "stage11_vortex_core_sweep.json"
    md_path = _LAB / "stage2" / "docs" / "STAGE2_VORTEX_CORE.md"
    json_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    sweep_path.write_text(json.dumps(sweep, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(build_markdown(out, sweep), encoding="utf-8")
    print(f"wrote {json_path}")
    print(f"wrote {sweep_path}")
    print(f"wrote {md_path}")
    print(json.dumps({
        "profiles": out["profiles"],
        "scenario_max_growth": {k: v["max_growth_rate"] for k, v in out["scenarios"].items()},
    }, indent=2))


def build_markdown(out: dict, sweep: list) -> str:
    lines = []
    a = lines.append
    a("# Stage 2, 2.8 — лаборатория устойчивости ядра вихря")
    a("")
    a("**Статус: reduced-order, явно декларированный экспериментальный стенд.**")
    a("Модуль: `lab/stage2/vortex_core_stability.py`; протоколы:")
    a("`lab/stage2/data/stage11_vortex_core.json` и `stage11_vortex_core_sweep.json`.")
    a("Пакет интегрирован из загруженного `tornado-lab-stage11-vortex-core-stability`")
    a("без изменений вычислительного ядра; тесты — `stage2/tests/test_vortex_core_stability.py`.")
    a("")
    a("## Что реализовано")
    a("")
    a("* Аналитические профили Рэнкина и Лэмба–Озеена: скорость, угловая скорость,")
    a("  осевая завихренность ζ = (1/r) d(rVθ)/dr, дискриминант Рэлея Φ = 2Ωζ;")
    a("  Φ < 0 — локальный признак центробежной неустойчивости для осесимметричных")
    a("  возмущений (не полное доказательство устойчивости).")
    a("* Геометрия сечения: R(θ,z) = R0 + Σ A_m cos(mθ+kz) + B_m sin(mθ+kz),")
    a("  моды m = 0,1,2,… (0 — дыхание, 1 — смещение/спираль, 2 — эллиптичность).")
    a("* Точная экспоненциальная эволюция заявленной модальной ОДУ и")
    a("  воспроизводимый сценарный эксперимент со свипом общего демпфирования.")
    a("")
    a("## Что НЕ реализовано (границы честности)")
    a("")
    a("Замыкание σ_m = g0 − ν(k²+m²) − d_m + cross_m — феноменологическое:")
    a("коэффициенты структур (иглы, кольца, винты, заклёпки) — гипотезы")
    a("пользователя, а не выведенные силы. Ранжирование сценариев — НЕ")
    a("доказательство стабилизации реальных торнадо. Это не DNS, не")
    a("задача на собственные значения линеаризованных Навье–Стокса и не")
    a("связка с атмосферным FV-решателем Stage 1.")
    a("")
    a("## Результаты прогона")
    a("")
    a("| Профиль | min Φ | доля отрицательных | вердикт |")
    a("|---|---|---|---|")
    for name, prof in out["profiles"].items():
        verdict = ("центробежно-устойчивый знак" if prof["negative_fraction"] == 0.0
                   else "есть отрицательная область")
        a(f"| {name} | {prof['min_rayleigh_discriminant']:.3e} | "
          f"{prof['negative_fraction']:.3f} | {verdict} |")
    a("")
    a("Локальный знак — не полное доказательство: у Лэмба–Озеена есть")
    a("вязкие/Кельвин-моды, у колец и винтов — эллиптическая неустойчивость;")
    a("добавление кольцевой или винтовой геометрии не обязательно стабилизирует.")
    a("")
    a("| Сценарий | max σ_m |")
    a("|---|---|")
    for name, sc in out["scenarios"].items():
        a(f"| {name} | {sc['max_growth_rate']:+.3f} |")
    a("")
    a("Свип общего демпфирования d ∈ [0, 0.25] монотонно опускает max σ_m:")
    worst_pre = sweep[0]["max_growth"]
    worst_post = sweep[-1]["max_growth"]
    a(f"от {worst_pre:+.3f} при d=0 до {worst_post:+.3f} при d=0.25.")
    a("")
    a("## Литература (проверено при подготовке пакета)")
    a("")
    a("1. Fabre, Sipp, Jacquin (2006), JFM — Kelvin-моды и сингулярные моды")
    a("   Лэмба–Озеена. https://doi.org/10.1017/S0022112006000018")
    a("2. Blanco-Rodríguez, Le Dizès (2016), JFM 804 — эллиптическая")
    a("   неустойчивость изогнутого Batchelor-вихря. https://doi.org/10.1017/jfm.2016.533")
    a("3. Widnall, Sullivan (1973), Proc. R. Soc. A 332 — устойчивость")
    a("   вихревых колец. https://doi.org/10.1098/rspa.1973.0029")
    a("4. Gallay, Smets — линейная устойчивость вихревых столбов")
    a("   (Oberwolfach Report 38/2019).")
    a("")
    a("## Воспроизведение")
    a("")
    a("```bash")
    a("cd lab")
    a("python stage2/run_vortex_core.py")
    a("python -m pytest stage2/tests/test_vortex_core_stability.py -q")
    a("```")
    a("")
    a("Следующий научный шаг (роадмап T-track): заменить феноменологическое")
    a("замыкание верифицированной дискретизацией задачи на собственные значения")
    a("линеаризованных Эйлера/НС для заданного базового профиля — дискретизация")
    a("2.2 (lattice matrix, верифицирована до 5.7e-8) для этого уже готова.")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    main()
