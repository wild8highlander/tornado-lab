"""Честная сверка мастер-модели с опубликованными эмпирическими диапазонами торнадо."""

from __future__ import annotations


def _range_score(val: float, lo: float, hi: float) -> tuple[float, str]:
    """Возвращает оценку 0..100% попадания значения в эмпирический интервал [lo, hi]."""
    if lo <= val <= hi:
        return 100.0, "MATCH"
    width = max(hi - lo, abs(lo) * 0.25, 1.0)
    dist = (lo - val) if val < lo else (val - hi)
    score = max(0.0, 100.0 * (1.0 - dist / (2.0 * width)))
    status = "PARTIAL" if score >= 40.0 else "MISMATCH"
    return round(score, 1), status


def evaluate_empirical_scorecard(
    si_metrics: dict,
    debris_metrics: dict,
    state_3d_summary: dict,
    z_trans_m: float = 250.0,
) -> dict:
    """Формирует прозрачную таблицу схожести модели с реальными наблюдениями торнадо.

    Эмпирические интервалы основаны на открытых радарных и лабораторных обзорах
    (типичный радиус ядра 50–200 м, пиковые скорости до 90–110 м/с у сильнейших,
    перенос 5–15 м/с, тонкий приземный слой притока ~10–20 м, наличие двухъячейкового
    центрального нисходящего канала и «глаза слабого эха» WEH < 1).
    """
    checks = []

    def add(name: str, model_val: float, unit: str, lo: float, hi: float, ref_note: str):
        sc, st = _range_score(model_val, lo, hi)
        checks.append(
            {
                "metric": name,
                "model_value": round(float(model_val), 3),
                "unit": unit,
                "empirical_range": [lo, hi],
                "score_pct": sc,
                "status": st,
                "reference_note": ref_note,
            }
        )

    add(
        "Радиус ядра (средняя/верхняя часть)",
        si_metrics["r_c_top_m"],
        "м",
        50.0,
        200.0,
        "Типичный порядок радиуса ядра реальных торнадо",
    )
    add(
        "Пиковая тангенциальная скорость (базовый профиль)",
        si_metrics["u_theta_max_ms"],
        "м/с",
        25.0,
        90.0,
        "От умеренных EF0–EF1 до сильных EF4 (пик экстремумов 90–110 м/с)",
    )
    add(
        "Скорость бокового переноса / сноса (Режим A)",
        state_3d_summary["crosswind_drift_mag_ms"],
        "м/с",
        1.0,
        15.0,
        "Типичный поступательный перенос вихря 5–15 м/с",
    )
    add(
        "Глубина переходного приземного слоя",
        z_trans_m,
        "м",
        10.0,
        30.0,
        "Эмпирическая глубина основного притока часто ~10–20 м AGL",
    )
    add(
        "Доля двухъячейкового противотока (w < 0)",
        si_metrics["counterflow_area_fraction"] * 100.0,
        "%",
        0.5,
        20.0,
        "Центральный нисходящий канал в двухъячейковых вихрях",
    )
    add(
        "Контраст WEH (пыль на оси / пик кольца)",
        debris_metrics["weh_axis_to_ring_ratio"],
        "доля",
        0.0,
        0.5,
        "Центробежный выброс обломков наружу («глаз слабого эха»)",
    )

    overall = round(sum(c["score_pct"] for c in checks) / len(checks), 1)
    return {
        "overall_similarity_pct": overall,
        "checks": checks,
        "honest_caveat": (
            "Итоговый балл отражает попадание в опубликованные диапазоны наблюдений и "
            "НЕ является доказательством предсказательной силы на реальном шторме. "
            "Главное открытое расхождение — слишком толстый приземный слой (z_trans=250 м "
            "против реальных ~10–20 м)."
        ),
    }
