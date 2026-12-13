"""Unit tests and checks against the published atlas."""
import io
import sys
import unittest
from pathlib import Path
from unittest.mock import Mock

import compare

ATLAS = compare.HERE.parents[1] / "results" / "residues.csv"


class ComparisonTests(unittest.TestCase):
    def test_boundaries_and_position_join(self):
        af = {1: 70, 2: 70, 3: 69.9, 4: 69.9}
        dr = {4: 0.6, 3: 0.5, 2: 0.6, 1: 0.5}
        self.assertEqual(compare.compare(af, dr, 70, 0.5), ({3}, {2}, {4}, {1}))
        with self.assertRaises(ValueError):
            compare.compare(af, {2: 0.3}, 70, 0.5)

    def test_invalid_input(self):
        for suffix, message in (("1,0.5", "duplicate"), ("2,nan", "Invalid"),
                                ("0,0.2", "Invalid"), ("2,1.1", "Invalid"),
                                ("2,0.5", "Incomplete")):
            path = Mock()
            path.open.return_value = io.StringIO(
                "protein,position,dr_bert\nFUS,1,0.4\nFUS," + suffix + "\n")
            with self.assertRaisesRegex(ValueError, message):
                compare.read_scores(path)

    def test_runs(self):
        self.assertEqual(compare.longest([]), "")
        self.assertEqual(compare.longest([7, 5, 1, 2, 8]), "1-2 | 7-8")

    def test_saved_reports(self):
        files = compare.reports(ATLAS)
        for name, rows in files.items():
            self.assertEqual(compare.serialize(rows), (compare.HERE / name).read_bytes())
            for r in rows:
                self.assertEqual(r["discordant"], r["low_plddt_only"] + r["high_dr_only"])
                self.assertEqual(r["n"], r["both"] + r["neither"] + r["discordant"])
        self.assertEqual(len(files["sensitivity.csv"]), 45)
        self.assertEqual([(r["protein"], r["low_plddt_only"], r["high_dr_only"],
                           r["gin_positions"], r["discordant_in_gin"])
                          for r in files["summary.csv"]],
                         [("FUS", 4, 9, 439, 13), ("TDP-43", 58, 1, 86, 4),
                          ("hnRNPA1", 2, 5, 130, 5)])

    def test_tdp_window(self):
        af = compare.read_scores(ATLAS, atlas=True)["TDP-43"]
        dr = compare.read_scores(compare.HERE / "dr_scores.csv")["TDP-43"]
        window = set(range(321, 331))
        self.assertEqual((min(af[i] for i in window), max(af[i] for i in window)), (53.53, 58.88))
        self.assertEqual([round(f(dr[i] for i in window), 3) for f in (min, max)], [0.257, 0.431])
        for cutoff, threshold, expected, size in [(70, 0.5, "314-336", 10),
                                                   (70, 0.4, "316-327", 9),
                                                   (70, 0.6, "312-339", 10),
                                                   (50, 0.5, "94-100", 0)]:
            low_only = compare.compare(af, dr, cutoff, threshold)[0]
            self.assertEqual(compare.longest(low_only), expected)
            self.assertEqual(len(low_only & window), size)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1].endswith(".csv"):
        ATLAS = Path(sys.argv.pop(1))
    unittest.main()
