from __future__ import annotations

import csv
import gzip
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"


def load_json(name: str):
    return json.loads((CURATED / name).read_text(encoding="utf-8"))


def load_csv(name: str) -> list[dict]:
    with (CURATED / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_gzip_csv(name: str) -> list[dict]:
    with gzip.open(CURATED / name, "rt", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


class WideCatalogTests(unittest.TestCase):
    def test_spc_actual_and_segment_tables_have_declared_scope(self):
        actual = load_gzip_csv("tornado_catalog.csv.gz")
        segments = load_gzip_csv("tornado_segment_catalog.csv.gz")
        self.assertEqual(len(actual), 73458)
        self.assertEqual(len(segments), 74956)
        self.assertEqual({row["record_scope"] for row in actual}, {"SPC_actual_single_tracks_source_declared"})
        self.assertEqual({row["record_scope"] for row in segments}, {"SPC_raw_database_dump_includes_segments"})
        self.assertEqual(min(int(row["year"]) for row in actual), 1950)
        self.assertEqual(max(int(row["year"]) for row in actual), 2025)
        # om is counted within year, not treated as a global unique key.
        counts = Counter((row["year"], row["om"]) for row in actual)
        self.assertTrue(all(int(row["om_occurrences_in_source"]) == counts[(row["year"], row["om"])] for row in actual))
        self.assertEqual(load_json("tornado_catalog_summary.json")["actual_rows"], len(actual))

    def test_loss_and_missing_data_are_not_silently_normalized(self):
        summary = load_json("tornado_catalog_summary.json")
        self.assertEqual(summary["loss_unit_counts"]["pre_1996_category_code"], 35431)
        self.assertEqual(summary["loss_unit_counts"]["million_usd_legacy"], 13865)
        self.assertEqual(summary["loss_unit_counts"]["whole_usd_extended_schema_inferred"], 24162)
        comparisons = load_csv("case_source_comparisons.csv")
        self.assertEqual(len(comparisons), 12)
        self.assertEqual({row["match_basis"] for row in comparisons}, {
            "exact_full_dump_match", "exact_time_same_date_state_rating", "nearest_time_within_120_minutes",
        })
        # The named Tuscaloosa case must not pull unrelated same-day tornadoes
        # into the source comparison table.
        self.assertEqual(sum(row["case_name"] == "Tuscaloosa–Birmingham (2011)" for row in comparisons), 2)
        self.assertTrue(all(row["loss_unit_qc"] for row in comparisons))

    def test_ncei_segments_locations_and_candidates_are_separate(self):
        summary = load_json("ncei_reconciliation_summary.json")
        self.assertEqual(summary["years"], ["1999", "2005", "2006", "2007", "2008", "2011", "2013", "2016", "2020"])
        self.assertEqual(summary["ncei_tornado_segments"], 12783)
        self.assertEqual(summary["ncei_location_rows"], 21324)
        segments = load_csv("ncei_tornado_segments.csv")
        locations = load_csv("ncei_tornado_locations.csv")
        candidates = load_csv("ncei_spc_candidates.csv")
        self.assertEqual(len(segments), summary["ncei_tornado_segments"])
        self.assertEqual(len(locations), summary["ncei_location_rows"])
        self.assertEqual(len(candidates), summary["spc_candidate_pairs"])
        self.assertTrue(all(row["strong_candidate_flag"] == "0" for row in candidates if row["rating_scope_difference_flag"] == "1"))
        moore = {row["event_id"]: row for row in segments if row["year"] == "2013" and row["event_id"] in {"451537", "451572"}}
        self.assertEqual(set(moore), {"451537", "451572"})
        self.assertEqual(moore["451537"]["spc_match_status"], "provisional_candidate")
        self.assertEqual(moore["451572"]["spc_match_status"], "unique_strong_candidate")
        self.assertEqual(moore["451572"]["fatality_row_count"], "24")
        self.assertIn("08/01/2013", moore["451572"]["fatality_date_counts"])

    def test_indicator_categories_and_missing_coverage_are_explicit(self):
        library = load_csv("indicator_library.csv")
        categories = {row["category"] for row in library}
        self.assertTrue({"case_event_indicator", "catalog_aggregate", "ncei_year_aggregate", "environmental_observation", "radar_observation", "model_output", "descriptive_comparison_not_validation"}.issubset(categories))
        self.assertTrue(all(row["physical_comparable"] == "false" for row in library if row["category"] in {"model_output", "descriptive_comparison_not_validation"}))
        coverage = load_csv("indicator_coverage.csv")
        statuses = {row["status"] for row in coverage}
        self.assertIn("not_acquired", statuses)
        self.assertIn("not_possible_with_current_mapping", statuses)
        self.assertTrue(any(row["event_key"] == "NCEI:OTHER_YEARS" for row in coverage))
        for filename in ["event_indicators.csv", "environmental_indicators.csv", "radar_indicators.csv", "model_indicators.csv"]:
            self.assertTrue((CURATED / filename).exists(), filename)
        self.assertEqual({row["category"] for row in load_csv("environmental_indicators.csv")}, {"environmental_observation", "derived_environmental_indicator"})
        self.assertEqual({row["category"] for row in load_csv("model_indicators.csv")}, {"model_output", "descriptive_comparison_not_validation"})


if __name__ == "__main__":
    unittest.main()
