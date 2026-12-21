from __future__ import annotations

import csv
import json
import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"
sys.path.insert(0, str(ROOT / "scripts"))


def load_json(name: str):
    return json.loads((CURATED / name).read_text(encoding="utf-8"))


def load_csv(name: str) -> list[dict]:
    with (CURATED / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


class MooreSampleTests(unittest.TestCase):
    def test_event_reconciliation(self):
        checks = load_json("moore_event_reconciliation.json")["checks"]
        self.assertEqual(checks["ncei_event_ids"], ["451537", "451572"])
        self.assertEqual(checks["ncei_counties"], ["MCCLAIN", "CLEVELAND"])
        self.assertEqual(checks["ncei_ef_ratings"], ["EF4", "EF5"])
        self.assertAlmostEqual(checks["length_sum_miles"], 13.85)
        self.assertEqual(checks["injury_sum"], 212)
        self.assertEqual(checks["death_sum"], 24)
        for key in ("length_matches", "injuries_match", "fatalities_match", "coordinate_continuity", "spc_start_matches_first_segment", "spc_end_matches_second_segment", "property_loss_matches"):
            self.assertTrue(checks[key], key)
        self.assertEqual(checks["utc_start"], "2013-05-20T19:56:00Z")
        self.assertEqual(checks["utc_end"], "2013-05-20T20:35:00Z")
        self.assertEqual(checks["local_cdt_start"], "2013-05-20T14:56:00-0500")
        reconciliation = load_json("moore_event_reconciliation.json")
        self.assertEqual(reconciliation["fatalities_file"]["fatality_date_counts"], {
            "05/20/2013 00:00:00": 23, "08/01/2013 00:00:00": 1,
        })
        self.assertEqual(
            reconciliation["source_time_qc"]["nws_event_page"]["status"],
            "mixed_source_labels_retained",
        )

    def test_sounding_profiles_and_derived_shear(self):
        profiles = load_csv("moore_soundings.csv")
        indices = load_csv("moore_sounding_indices.csv")
        self.assertEqual(len(profiles), 228)
        self.assertEqual({row["station_id"] for row in profiles}, {"72357"})
        self.assertEqual({row["observation_utc"] for row in profiles}, {"2013-05-20T12:00:00Z", "2013-05-20T18:00:00Z"})
        self.assertEqual(len(indices), 2)
        last = indices[-1]
        self.assertEqual(last["observation_utc"], "2013-05-20T18:00:00Z")
        self.assertAlmostEqual(float(last["most_unstable_cape_j_kg"]), 3316.2)
        self.assertGreater(float(last["bulk_wind_difference_0_6km_agl_m_s"]), 0)
        self.assertIn("not SPC STP", last["bulk_shear_derivation"])
        # The source has missing wind values at some high levels; they must not
        # be silently shifted into the thermodynamic columns.
        high = [row for row in profiles if row["observation_utc"].endswith("18:00:00Z") and row["pressure_hpa"] == "10.2"]
        self.assertEqual(len(high), 1)
        self.assertEqual(high[0]["wind_direction_deg"], "")
        self.assertEqual(high[0]["wind_speed_m_s"], "")

    def test_radar_sample_preserves_split_cut_moments(self):
        summary = load_json("ktlx_20130520_201643_summary.json")
        self.assertEqual(summary["volume_start_utc"], "2013-05-20T20:16:43Z")
        self.assertEqual(summary["volume_end_utc"], "2013-05-20T20:20:50Z")
        self.assertEqual(summary["sweeps"][0]["fields"]["velocity"]["valid_gates"], 0)
        self.assertGreater(summary["sweeps"][1]["fields"]["velocity"]["valid_gates"], 0)
        self.assertEqual(summary["sweeps"][1]["fields"]["cross_correlation_ratio"]["valid_gates"], 0)
        with np.load(CURATED / "ktlx_20130520_201643_low_sweeps.npz") as data:
            self.assertEqual(data["sweep0_reflectivity"].shape, (720, 380))
            self.assertEqual(data["sweep1_velocity"].shape, (720, 380))
            self.assertEqual(int(np.isfinite(data["sweep0_velocity"]).sum()), 0)
            self.assertGreater(int(np.isfinite(data["sweep1_velocity"]).sum()), 0)
            self.assertEqual(int(np.isfinite(data["sweep1_cross_correlation_ratio"]).sum()), 0)
            for sweep in summary["sweeps"]:
                index = sweep["sweep_index"]
                self.assertEqual(sweep["field_statistics_scope"], "selected range gates; see sample_range_m")
                for field, stats in sweep["fields"].items():
                    expected = int(np.isfinite(data[f"sweep{index}_{field}"]).sum())
                    self.assertEqual(stats["valid_gates"], expected, (index, field))
        self.assertEqual(len(load_csv("ktlx_20130520_201643_gate_sample.csv")), summary["gate_sample_rows"])

    def test_comparison_is_not_a_validation_claim(self):
        manifest = load_json("comparison_manifest.json")
        self.assertFalse(manifest["validation_claim"])
        self.assertTrue(manifest["status"].startswith("descriptive_only"))
        self.assertTrue(all(row["comparable"] == "false" for row in manifest["rows"]))
        empirical = load_csv("empirical_indicators.csv")
        self.assertTrue(empirical)
        self.assertNotIn("model_output", {row["category"] for row in empirical})
        model = load_csv("model_diagnostics.csv")
        self.assertTrue(model)
        self.assertEqual({row["category"] for row in model}, {"model_output"})

    def test_inventory_and_large_download_guard(self):
        inventory = load_csv("empirical_inventory.csv")
        manifest = json.loads((ROOT / "data" / "source_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(len(inventory), manifest["source_count"])
        self.assertGreaterEqual(len(inventory), 24)
        source_ids = {row["source_id"] for row in inventory}
        self.assertTrue({"spc_2013_torn", "ncei_details_2013", "nexrad_level2", "wyoming_oun_1200"}.issubset(source_ids))
        nexrad = manifest["nexrad_ktlx_2013_05_20_inventory"]
        self.assertEqual(nexrad["object_count"], 323)
        self.assertEqual(nexrad["total_compressed_bytes"], 2445066817)
        acquisition = json.loads((ROOT / "data" / "raw" / "acquisition_manifest.json").read_text(encoding="utf-8"))
        self.assertFalse(acquisition["full_day_download_performed"])
        with (ROOT / "data" / "raw_file_manifest.csv").open(newline="", encoding="utf-8") as f:
            raw_rows = list(csv.DictReader(f))
        self.assertEqual(len(raw_rows), manifest["raw_file_count"])
        self.assertEqual(len(raw_rows), 57)
        expected_raw_paths = {row["path"] for row in raw_rows}
        actual_raw_paths = {str(path.relative_to(ROOT)) for path in (ROOT / "data" / "raw").iterdir() if path.is_file()}
        # A compact distribution ZIP may omit explicitly manifested raw files;
        # the full workspace may still contain them.  Never allow an unlisted
        # missing or unexpected raw file.
        archive_manifest_path = ROOT / "ARCHIVE_MANIFEST.json"
        archive_omissions = set()
        if archive_manifest_path.exists():
            archive_manifest = json.loads(archive_manifest_path.read_text(encoding="utf-8"))
            archive_omissions = {row["path"] for row in archive_manifest.get("omitted_files", [])}
        self.assertTrue(archive_omissions.issubset(expected_raw_paths))
        self.assertTrue(expected_raw_paths - actual_raw_paths <= archive_omissions)
        self.assertFalse(actual_raw_paths - expected_raw_paths)
        self.assertTrue(any(row["role"] == "decompressed_derivative" for row in raw_rows))


if __name__ == "__main__":
    unittest.main()
