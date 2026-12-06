"""Offline unit tests and exact reproduction checks for the frozen analysis."""

import csv
import json
import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree as ET

from analyze import HERE, analyze, build, expand
from fetch import parse, runs, sha


class MappingTests(unittest.TestCase):
    def test_inclusive_gaps(self):
        self.assertEqual(runs([4, 1, 2, 4]), [[1, 2], [4, 4]])
        self.assertEqual(expand([[1, 2], [4, 4]], 4), {1, 2, 4})
        for bad in ([[0, 2]], [[1, 5]], [[2, 3], [3, 4]]):
            with self.assertRaises(ValueError):
                expand(bad, 4)

    def test_missing_coordinates_and_canonical_gap(self):
        def res(n, author, missing=False):
            tag = (
                '<residueDetail property="Annotation">Not_Observed</residueDetail>'
                if missing
                else ""
            )
            return (
                f'<residue><crossRefDb dbSource="PDB" dbAccessionId="demo" dbResNum="{author}" dbChainId="X"/>'
                f'<crossRefDb dbSource="UniProt" dbAccessionId="TEST" dbResNum="{n}" dbResName="A"/>{tag}</residue>'
            )

        def xml(body):
            return '<entry xmlns="urn:test" dbAccessionId="demo">' + body + "</entry>"

        raw = xml(res(1, -1) + res(2, "null", True) + res(4, 3))
        _, m = parse(raw, "demo", "TEST", "AAAA")
        self.assertEqual(
            m["X"], {"mapped": [[1, 2], [4, 4]], "observed": [[1, 1], [4, 4]]}
        )
        with self.assertRaises(ValueError):
            parse(xml(res(1, "null")), "demo", "TEST", "AAAA")
        with self.assertRaises(ValueError):
            parse(raw, "demo", "TEST", "BAAA")

    def test_exact_cutoff_and_duplicate_chains(self):
        c = {"mapped": [[1, 3]], "observed": [[1, 2]]}
        e = {"method": "NMR", "chains": {"A": c, "B": c}}
        t = {
            "name": "test",
            "entries": {"demo": e},
            "length": 4,
            "plddt": [70, 69.99, 90, 0],
        }
        s, rows, r = analyze("test", t)
        self.assertEqual(
            [
                s[k]
                for k in [
                    "both",
                    "observed_below",
                    "above_or_equal_unobserved",
                    "neither",
                ]
            ],
            [1] * 4,
        )
        self.assertEqual([x["pdb_count"] for x in r], [1, 1, 0, 0])
        self.assertEqual(
            next(x["observed"] for x in rows if x["scenario"] == "two_entries"), 0
        )


class FrozenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        raw = (HERE / "snapshot.json").read_bytes()
        cls.snapshot = json.loads(raw)
        cls.digest = sha(raw)

    def test_provenance(self):
        self.assertEqual(self.digest, (HERE / "snapshot.sha256").read_text().split()[0])
        with (HERE / "coverage_audit.csv").open() as f:
            audit = list(csv.DictReader(f))
        checked = {
            (r["accession"], r["pdb_id"]): int(r["chains_checked"]) for r in audit
        }
        expected = {}
        for a, t in self.snapshot["targets"].items():
            self.assertEqual(t["version"], 6)
            for code, e in t["entries"].items():
                self.assertEqual(e["sifts_date"], "2026-11-30")
                self.assertRegex(e["xml_sha256"], r"^[a-f0-9]{64}$")
                expected[(a, code)] = len(e["chains"])
        self.assertEqual(checked, expected)
        self.assertEqual((len(checked), sum(checked.values())), (140, 441))

    def test_counts(self):
        expected = {
            "P35637": (526, 304, 122, 122, 90),
            "Q13148": (414, 412, 217, 217, 215),
            "P09651": (372, 268, 181, 181, 181),
        }
        self.assertEqual(set(expected), set(self.snapshot["targets"]))
        for a, t in self.snapshot["targets"].items():
            s, rows, r = analyze(a, t)
            repeat = next(x for x in rows if x["scenario"] == "two_entries")
            self.assertEqual(
                (len(r), s["observed"], s["at_or_above"], s["both"], repeat["both"]),
                expected[a],
            )
            for row in rows:
                self.assertEqual(
                    sum(
                        row[k]
                        for k in (
                            "both",
                            "observed_below",
                            "above_or_equal_unobserved",
                            "neither",
                        )
                    ),
                    len(r),
                )
        c = self.snapshot["targets"]["P35637"]["entries"]["5yvg"]["chains"]["X"]
        self.assertEqual(c, {"mapped": [[1, 526]], "observed": [[509, 526]]})

    def test_rebuild(self):
        with tempfile.TemporaryDirectory(dir=HERE) as td:
            out = Path(td)
            build(HERE / "snapshot.json", out)
            ET.parse(out / "atlas.svg")
            for name in ["summary.csv", "residues.csv", "sensitivity.csv", "atlas.svg"]:
                self.assertEqual(
                    (out / name).read_bytes(),
                    (HERE / "results" / name).read_bytes(),
                    name,
                )


if __name__ == "__main__":
    unittest.main()
