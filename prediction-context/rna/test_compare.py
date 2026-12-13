"""Run from this folder with python3 -B test_compare.py [path/to/6SNJ.pdb]."""
import csv
import io
import json
from pathlib import Path
import sys
import unittest
import compare

PDB = None


class Checks(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((compare.ROOT / "prediction.json").read_text())

    def test_mfe_pairs(self):
        compare.check_prediction(self.data)
        self.data["pairs"][0][0] = 2
        with self.assertRaises(ValueError):
            compare.check_prediction(self.data)

    def test_invalid_probability_or_structure(self):
        self.data["pairs"][-1][-1] = 1.01
        with self.assertRaises(ValueError):
            compare.check_prediction(self.data)
        self.data["pairs"][-1][-1] = 0.5
        self.data["dot_bracket"] = ")" * 28
        with self.assertRaises(ValueError):
            compare.check_prediction(self.data)

    def test_all_contacts_count_and_cutoff_is_inclusive(self):
        # An intact central contact alone cannot pass a broken outer contact.
        m = {1: {"N1": (0, 0, 0), "N6": (0, 1, 0)},
             2: {"N3": (2.9, 0, 0), "O4": (3.5, 1, 0)}}
        self.assertEqual(compare.score_pair([m], 1, 2, "AU")[3:], (0, 1, 1))
        self.assertEqual(compare.score_pair([m], 2, 1, "UA")[3:], (0, 1, 1))

    def test_invalid_pdb(self):
        with self.assertRaisesRegex(ValueError, "bytes differ"):
            compare.compare(Path(__file__), io.StringIO())
        with self.assertRaisesRegex(ValueError, "18 complete"):
            compare.read_models([], self.data)

    def test_saved_counts(self):
        with (compare.ROOT / "comparison.csv").open(newline="") as stream:
            rows = list(csv.reader(stream))[1:]
        self.assertEqual(len(rows), 11)
        for row, (i, j, prob) in zip(rows, self.data["pairs"]):
            self.assertEqual(list(map(int, row[:4])), [i, j, i+90, j+90])
            self.assertEqual(float(row[5]), prob)
            self.assertEqual(row[-3:], ["0" if i == 11 else "18"] * 3)
        self.assertEqual(rows[-1][6:9], ["N3-N1", "20.7018", "22.5556"])

    def test_original_pdb(self):
        if PDB is None:
            self.skipTest("Pass the PDB path for integration checks")
        stream = io.StringIO()
        compare.compare(PDB, stream)
        self.assertEqual(stream.getvalue(), (compare.ROOT / "comparison.csv").read_text())
        self.data["sequence"] = "C" + self.data["sequence"][1:]
        with self.assertRaisesRegex(ValueError, "sequence mismatch"):
            compare.read_models(PDB.read_text().splitlines(), self.data)


if __name__ == "__main__":
    if len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
        PDB = Path(sys.argv.pop(1))
    unittest.main()
