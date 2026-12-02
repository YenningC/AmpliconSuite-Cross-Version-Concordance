"""Controlled, synthetic AC changes on the same archived reconstruction."""
import csv
import tempfile
import unittest
from pathlib import Path

from ascompare.cohort_report import _normal_run, _pair, _summary, write_cohort_report


def run_row(sample, ac, labels, **kwargs):
    row = {"sample_id": sample, "aa_id": "source", "ac_id": ac, "patient_id": sample,
           "role": "executed", "aa_identity": f"graph-{sample}", "cancer_type": "HCC",
           "reference_build": "hg19", "status": "ok", "supported_labels": ["ecDNA", "BFB", "Linear"],
           "amplicons": [{"amplicon_id": "1", "labels": labels, "intervals": [["chr1", 0, 15]] if labels else []}]}
    return _normal_run({**row, **kwargs})


class CohortReportTests(unittest.TestCase):
    def test_file_outputs_and_missingness(self):
        old, ref = "1.5.2", "2.0.1"
        runs = [run_row("S", old, ["Linear", "BFB"]), run_row("S", ref, ["ecDNA", "BFB"]),
                run_row("Z", old, [], status="zero_amplicons", amplicons=[]),
                run_row("Z", ref, [], status="zero_amplicons", amplicons=[]),
                run_row("U", ref, []), run_row("H", old, ["ecDNA"], role="historical"),
                run_row("S", old, [], role="historical")]
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            native = out / "jobs" / "S" / ref / "attempt_0001"
            (native / "ac").mkdir(parents=True)
            runs[1]["run_dir"] = str(native)
            runs[1]["amplicons"][0]["decomposition_class"] = "Cyclic"
            write_cohort_report(out, runs, ref)

            def read(name):
                with (out / name).open() as handle:
                    return list(csv.DictReader(handle, delimiter="\t"))

            aggregate = read("cohort_concordance.tsv")[0]
            self.assertEqual((aggregate["n_submitted"], aggregate["n_evaluable"], aggregate["negative_to_positive"]),
                             ("4", "1", "1"))
            self.assertFalse(any("ci95" in col or col.endswith("_p") for col in aggregate))
            report = (out / "cohort_report.md").read_text()
            self.assertIn("固定参考为 **AC 2.0.1**", report)
            self.assertIn("## 整例 ecDNA 状态变化", report)
            self.assertIn("0/1", report)
            for word in ("置信区间", "等效性检验", "sign test", "confidence interval"):
                self.assertNotIn(word, report)
            self.assertEqual(len(read("figure_index.tsv")), 5)
            self.assertTrue((out / "sample_figures" / "S__ref_AC_2.0.1.png").is_file())
            unified = read("unified_amplicon_calls.tsv")
            self.assertEqual(len(unified), 4)
            call = next(r for r in unified if r["sample_id"] == "S")
            self.assertEqual(call["ac_output_path"], "jobs/S/2.0.1/attempt_0001/ac")
            self.assertEqual(call["decomposition_class"], "Cyclic")
            arch = next(r for r in read("historical_label_changes.tsv") if r["sample_id"] == "S")
            self.assertEqual(arch["status"], "matched_id")
            self.assertEqual(arch["labels_added"], '["BFB", "ecDNA"]')
            self.assertEqual(read("historical_label_changes.tsv")[0]["proven_same_graph_and_runtime"], "False")
            self.assertTrue((out / "cohort_ladder_ref_AC_2.0.1.png").stat().st_size > 100)
            outcomes = {r["status"] for r in read("sample_pairs.tsv")}
            self.assertTrue({"zero_amplicons", "unevaluable", "historical_unverified", "ok"} <= outcomes)
            change = read("amplicon_changes.tsv")[0]
            self.assertEqual(change["common_labels_added"], '["ecDNA"]')
            self.assertEqual(change["common_labels_removed"], '["Linear"]')
            self.assertEqual(change["interval_jaccard"], "1.0")

    def test_patient_weight_and_direction(self):
        specs = [("A1", "P", 0, 1), ("A2", "P", 0, 1), ("B", "Q", 1, 0)]
        paired = []
        for s, patient, a, b in specs:
            x = run_row(s, "old", ["ecDNA"] * a, patient_id=patient)
            y = run_row(s, "ref", ["ecDNA"] * b, patient_id=patient)
            paired.append(_pair(x, y)[0])
        row = _summary(paired, "old", "ref", "all", "")
        self.assertEqual(row["n_ecDNA_patients"], 2)
        self.assertEqual((row["negative_to_positive"], row["positive_to_negative"]), (2, 1))
        self.assertAlmostEqual(row["sample_delta_pp"], 100 / 3)
        self.assertEqual(row["patient_delta_pp"], 0)
        self.assertEqual(row["label_mean_unit"], "patient")

    def test_scope_support_and_alignment(self):
        a, b = run_row("S", "1", ["BFB"]), run_row("S", "2", ["BFB", "FAN"])
        b["supported_labels"].append("FAN")
        row, details = _pair(a, b)
        self.assertEqual(row["reference_only_supported"], ["FAN"])
        self.assertEqual(row["common_label_agreement"], 1)
        self.assertEqual(details[0]["common_labels_added"], [])
        row, details = _pair(_normal_run({**a, "aa_scope": "provided_pairs"}), b)
        self.assertEqual(row["status"], "provided_pairs_only")
        self.assertEqual(len(details), 1)
        self.assertNotIn("old_ecDNA", row)
        self.assertEqual(_pair(a, dict(b, aa_identity="different"))[0]["status"], "identity_mismatch")
        self.assertEqual(_pair(a, dict(b, amplicons=[]))[0]["status"], "incomplete")

    def test_signal_only_and_interval_limits(self):
        a = run_row("S", "old", [])
        b = run_row("S", "ref", [])
        row, detail = _pair(a, b)
        self.assertEqual(row["n_signal_amplicons"], 0)
        self.assertIsNone(row["signal_amplicon_agreement"])
        self.assertIsNone(detail[0]["interval_jaccard"])
    def test_sensitivity_denominator_and_limited_archives(self):
        def pair(sample, labels, aa_scope, **extra):
            a = run_row(sample, "old", [], aa_scope=aa_scope, **extra)
            b = run_row(sample, "ref", labels, aa_scope=aa_scope, **extra)
            return _pair(a, b)[0]

        rows = [pair("W", ["ecDNA"], "whole_sample"),
                pair("L", ["ecDNA"], "selected_regions"),
                pair("P", ["ecDNA"], "provided_pairs"),
                pair("Z", [], "whole_sample", status="zero_amplicons", amplicons=[]),
                pair("UZ", [], "unknown_scope", status="zero_amplicons", amplicons=[])]
        stats = _summary(rows, "old", "ref", "all", "")
        self.assertEqual(stats["n_evaluable"], 3)
        self.assertEqual(stats["n_complete_classified"], 1)
        self.assertEqual(stats["n_ecDNA_pairs"], 1)
        self.assertEqual(stats["n_documented_whole_zero"], 1)
        self.assertEqual(stats["n_zero_scope_limited"], 1)
        self.assertEqual(stats["n_ecDNA_including_confirmed_zero"], 2)
        self.assertEqual(stats["reference_positive_pct_including_zero"], 50)
        self.assertEqual(stats["n_label_patients"], 3)

    def test_class_specific_interval_changes_even_if_total_union_identical(self):
        a, b = run_row("S", "1", ["BFB", "ecDNA"]), run_row("S", "2", ["BFB", "ecDNA"])
        a["amplicons"][0]["label_intervals"] = {"ecDNA": [["chr1", 0, 5]], "BFB": [["chr1", 5, 15]]}
        b["amplicons"][0]["label_intervals"] = {"ecDNA": [["chr1", 5, 15]], "BFB": [["chr1", 0, 5]]}
        _, detail = _pair(a, b)
        self.assertEqual(detail[0]["interval_jaccard"], 1)
        self.assertEqual(detail[0]["label_interval_changes"]["ecDNA"]["jaccard"], 0)

    def test_region_metrics_keep_changes_without_label_switches(self):
        def pair(sid, patient, before, after):
            entries = []
            for ac, spans in (("old", before), ("ref", after)):
                record = run_row(sid, ac, [], patient_id=patient)
                record["amplicons"] = [
                    {"amplicon_id": str(i), "labels": ["Linear"] if size else [],
                     "intervals": [["chr1", 0, size]] if size else []}
                    for i, size in enumerate(spans)
                ]
                entries.append(record)
            return _pair(*entries)[0]
        x = pair("A1", "A", [20, 10, 0], [10, 10, 0])
        self.assertEqual(x["common_label_agreement"], 1)
        self.assertEqual(x["n_interval_amplicons"], 2)
        self.assertEqual(x["n_changed_interval_amplicons"], 1)
        self.assertEqual(x["interval_jaccard"], .75)
        self.assertEqual(x["candidate_only_feature_bp"], 10)
        y = pair("A2", "A", [0], [20])
        self.assertEqual(y["interval_jaccard"], 0)
        z = pair("B", "B", [8], [8])
        output = _summary([x, y, z], "old", "ref", "all", "")
        self.assertEqual(output["n_interval_patients"], 2)
        self.assertEqual(output["n_interval_amplicons"], 4)
        self.assertEqual(output["n_changed_interval_amplicons"], 2)
        self.assertEqual(output["reference_only_feature_bp"], 20)
        self.assertEqual(output["interval_jaccard"], ((.75 + 0) / 2 + 1) / 2)
        self.assertEqual(output["interval_mean_unit"], "patient")

    def test_selected_only_markdown_has_no_sample_prevalence_table(self):
        from ascompare.cohort_report import _markdown
        old = run_row("S", "1", ["Linear"], aa_scope="selected_regions", patient_id="")
        new = run_row("S", "2", ["Linear"], aa_scope="selected_regions", patient_id="")
        row, _ = _pair(old, new)
        total = _summary([row], "1", "2", "all", "")
        report = _markdown("2", [total], [old, new])
        self.assertIn("本次仅比较选定区域", report)
        self.assertNotIn("## 整例", report)
        self.assertEqual(total["interval_jaccard"], 1)
        self.assertEqual(total["interval_mean_unit"], "sample")

    def test_unknown_clustering_and_unsupported_ecdna(self):
        old = run_row("S", "old", [], patient_id="")
        new = run_row("S", "ref", [], patient_id="")
        row, _ = _pair(old, new)
        out = _summary([row], "old", "ref", "all", "")
        self.assertEqual(out["n_evaluable"], 1)
        self.assertIsNone(out["patient_delta_pp"])
        self.assertEqual(out["common_label_agreement"], 1)
        self.assertEqual(out["label_mean_unit"], "sample")
        self.assertEqual(out["n_label_matches"], 1)
        row, _ = _pair(dict(old, supported_labels=["BFB"]), new)
        self.assertNotIn("old_ecDNA", row)


if __name__ == "__main__":
    unittest.main()
