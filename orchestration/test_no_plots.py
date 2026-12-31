"""Numerical completion must retain scientific outputs and never inspect plots."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import guard
import no_plots


class NoPlotsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.config = {"outdir": str(self.root / "results"), "resolution": 4000}
        self.batch = self.root / "batch.yaml"
        self.batch.write_text(json.dumps({"comparisons": [
            {"name": "A_vs_B", "sample_a": "A", "sample_b": "B"}]}))

    def products(self):
        for path, columns in no_plots.numerical_products("A_vs_B", self.config):
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("w") as h:
                writer = csv.writer(h, delimiter="\t")
                writer.writerow(columns)

    def test_targets_include_classification_and_have_no_figure_dependencies(self):
        targets = no_plots.numerical_targets(["A_vs_B"], self.config)
        self.assertTrue(any(x.endswith("boundary_annotated.tsv") for x in targets))
        self.assertTrue(any(x.endswith("boundary_events.tsv") for x in targets))
        self.assertTrue(any(x.endswith("boundary_strength_summary.tsv") for x in targets))
        self.assertTrue(any(x.endswith("boundary_point_map.tsv") for x in targets))
        self.assertFalse(any("heatmap" in x or "figures" in x for x in targets))

    def test_numerical_results_accept_empty_loci_and_do_not_open_plot_tree(self):
        self.products()
        original = Path.open

        def checked(path, *args, **kwargs):
            if "heatmap" in str(path) or "figures" in str(path):
                raise AssertionError("No image/provenance scan is allowed")
            return original(path, *args, **kwargs)

        with patch.object(Path, "open", checked):
            result = no_plots.audit_numerical(self.batch, self.config)
        self.assertEqual(result.status.tolist(), ["ready"])
        self.assertEqual(result.figures_status.tolist(), ["disabled_by_user"])

    def test_missing_or_truncated_classification_is_not_complete(self):
        self.products()
        target = Path(no_plots.numerical_targets(["A_vs_B"], self.config)[0])
        target.write_text("chrom\tpoint_state\nchr1\n")
        self.assertEqual(no_plots.audit_numerical(self.batch, self.config).status.tolist(), ["invalid"])
        target.unlink()
        self.assertEqual(no_plots.audit_numerical(self.batch, self.config).status.tolist(), ["invalid"])

    def test_final_summary_does_not_wait_for_or_claim_figures(self):
        self.products()
        result = no_plots.audit_numerical(self.batch, self.config)
        no_plots.publish_numerical(self.root / "run", self.config, result)
        summary = self.root / "run/summary"
        self.assertTrue((summary / "comparison_summary.tsv").is_file())
        self.assertTrue((summary / "boundary_class_counts.tsv").is_file())
        self.assertFalse((summary / "figures_index.tsv").exists())
        report = json.loads((summary / "completion_scope.json").read_text())
        self.assertFalse(report["figures_required"])
        self.assertEqual(report["accepted_comparisons"], 1)

    def test_guard_blocks_disabled_plot_without_submitting(self):
        root = self.root / "guard"
        guard.initialize(root, {"disabled_rules": sorted(no_plots.PLOT_RULES)})
        script = self.root / "plot.sh"
        script.write_text('# properties = {"output": ["plot.png"], "input": [], "params": {}}\n')
        with patch.object(guard, "launch") as launch:
            with self.assertRaisesRegex(ValueError, "disabled"):
                guard.submit(root, 1, "plot_locus_heatmap_batch", script)
            launch.assert_not_called()


if __name__ == "__main__":
    unittest.main()
