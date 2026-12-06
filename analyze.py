"""Offline descriptive analysis. Python 3.10+, standard library only."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from fetch import check, runs, sha

HERE = Path(__file__).resolve().parent
SCENARIOS = (
    "primary",
    "threshold_50",
    "threshold_90",
    "two_entries",
    "chains_30plus",
    "exclude_NMR",
)


def expand(intervals, length):
    vals = set()
    for left, right in intervals:
        check(1 <= left <= right <= length, f"Invalid range {left}-{right}")
        vals.update(range(left, right + 1))
    check(runs(vals) == intervals, "Unsorted, overlapping or adjacent ranges")
    return vals


def analyze(acc, t):
    n, scores = t["length"], t["plddt"]
    check(len(scores) == n and all(0 <= v <= 100 for v in scores), acc)
    hits, mapped, long_chain, non_nmr = Counter(), set(), set(), set()
    largest, present = 0, 0
    for code, e in t["entries"].items():
        union = set()
        for chain in e["chains"].values():
            m = expand(chain["mapped"], n)
            o = expand(chain["observed"], n)
            check(o <= m, code)
            mapped.update(m)
            union.update(o)
            largest = max(largest, len(o))
            if len(o) >= 30:
                long_chain.update(o)
        hits.update(union)  # a position counts at most once per distinct PDB ID
        present += bool(union)
        if e["method"] != "NMR":
            non_nmr.update(union)
    observed = set(hits)
    repeat = {i for i, count in hits.items() if count >= 2}
    rows = []
    for scenario in SCENARIOS:
        cutoff = {"threshold_50": 50, "threshold_90": 90}.get(scenario, 70)
        obs = {
            "two_entries": repeat,
            "chains_30plus": long_chain,
            "exclude_NMR": non_nmr,
        }.get(scenario, observed)
        high = {i for i, v in enumerate(scores, 1) if v >= cutoff}
        both = len(obs & high)
        rows.append(
            {
                "accession": acc,
                "scenario": scenario,
                "length": n,
                "cutoff": cutoff,
                "observed": len(obs),
                "at_or_above": len(high),
                "both": both,
                "observed_below": len(obs - high),
                "above_or_equal_unobserved": len(high - obs),
                "neither": n - len(obs | high),
            }
        )
    main = rows[0]
    summary = dict(
        protein=t["name"],
        entries=len(t["entries"]),
        entries_with_coordinates=present,
        largest_single_chain=largest,
        any_mapping=len(mapped),
        **main,
    )
    residues = [
        {
            "accession": acc,
            "position": i,
            "plddt": f"{v:.2f}",
            "pdb_count": hits[i],
            "observed": int(i in observed),
        }
        for i, v in enumerate(scores, 1)
    ]
    return summary, rows, residues


def table(file, rows):
    with file.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def build(source, out):
    snapshot = json.loads(source.read_bytes())
    check(snapshot["schema"] == 1, "Unknown schema")
    out.mkdir(parents=True, exist_ok=True)
    stats = [analyze(a, t) for a, t in snapshot["targets"].items()]
    table(out / "summary.csv", [s for s, _, _ in stats])
    table(out / "sensitivity.csv", [r for _, rows, _ in stats for r in rows])
    table(out / "residues.csv", [r for _, _, rows in stats for r in rows])
    from figure import draw

    (out / "atlas.svg").write_text(draw(snapshot, stats), encoding="utf8")
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=HERE / "snapshot.json")
    p.add_argument("--out", type=Path, default=HERE / "results")
    args = p.parse_args()
    if args.input.resolve() == (HERE / "snapshot.json").resolve():
        expected = (HERE / "snapshot.sha256").read_text().split()[0]
        check(sha(args.input.read_bytes()) == expected, "Snapshot checksum mismatch")
    for s, _, _ in build(args.input, args.out):
        print(
            f"{s['protein']}: {s['observed']}/{s['length']} observed, {s['at_or_above']} at pLDDT >= 70, {s['both']} in both"
        )


if __name__ == "__main__":
    main()
