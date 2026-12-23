"""Check the revised S6A statistics without distributing source workbooks."""

import csv
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import figure_s6_statistics as stats


class FigureS6Tests(unittest.TestCase):
    def test_marker_thresholds(self):
        p = [None, 0.050001, 0.05, 0.01, 0.001001, 0.001, 0.0001, 0]
        self.assertEqual([stats.stars(x) for x in p],
                         ["NT", "ns", "*", "**", "**", "***", "****", "****"])
        for invalid in (-1, 2, float("nan")):
            with self.assertRaises(ValueError):
                stats.stars(invalid)

    def test_unequal_sample_counts_preserve_equal_lineage_weights(self):
        # Synthetic numbers with two or three observations per lineage.
        groups = {(9, name): values for name, values in zip(
            stats.EDITS + stats.CONTROLS, ([1, 3], [3, 4, 5], [5, 7], [7, 8, 9])
        )}
        delta, se, t, df, p = stats.fixed_contrast(groups, 9)
        self.assertEqual(delta, -4)
        self.assertAlmostEqual(se**2, 2 / 3)
        self.assertAlmostEqual(t, -4 / se)
        self.assertAlmostEqual(df, 64 / 19)
        self.assertTrue(0 < p < 1)

    def test_unknown_workbook_leaves_results_untouched(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / stats.WORKBOOK).write_bytes(b"unknown")
            result = root / stats.OUTPUTS["revised"]
            result.write_bytes(b"previous results")
            with self.assertRaisesRegex(ValueError, "Unknown Dataset S7"):
                stats.run_analysis(root, root)
            self.assertEqual(result.read_bytes(), b"previous results")

    @unittest.skipUnless(os.getenv("S7_PREPRINT") and os.getenv("S7_REVISED"),
                         "Supply both source archives to compare the two releases.")
    def test_archives(self):
        with TemporaryDirectory() as tmp:
            outputs = []
            for version, key in (("bioRxiv", "S7_PREPRINT"), ("revised", "S7_REVISED")):
                path = stats.run_analysis(Path(os.environ[key]), Path(tmp))
                self.assertEqual(path.name, stats.OUTPUTS[version])
                with path.open(encoding="utf-8", newline="") as handle:
                    rows = list(csv.DictReader(handle))
                self.assertEqual([r["day"] for r in rows], ["3", "9", "15"])
                self.assertEqual([r["marker"] for r in rows], ["NT", "**", "**"])
                self.assertEqual(rows[0]["p_raw"], "")
                self.assertEqual(rows[0]["p_holm"], "")
                cells = [address for r in rows for name in stats.LINEAGES
                         for address in r.pop(name + "_cells").split()]
                self.assertEqual(len(cells), 34)
                self.assertEqual(len(set(cells)), 34)
                outputs.append(rows)
            # The two files use different row numbers for some of the same observations.
            self.assertEqual(outputs[0], outputs[1])
