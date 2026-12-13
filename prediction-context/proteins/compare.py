"""Compare two descriptive flags on the canonical atlas positions. No network."""
import argparse
import csv
import io
import itertools
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROTEINS = {"P35637": ("FUS", 526), "Q13148": ("TDP-43", 414), "P09651": ("hnRNPA1", 372)}
LENGTHS = dict(PROTEINS.values())
GRID = tuple(itertools.product((50, 65, 70, 75, 90), (0.4, 0.5, 0.6)))


def read_scores(path, atlas=False):
    """Reject duplicate, missing, unknown, nonfinite or out-of-range observations."""
    scores = {name: {} for name in LENGTHS}
    key, limit = ("plddt", 100) if atlas else ("dr_bert", 1)
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            name = PROTEINS[row["accession"]][0] if atlas else row["protein"]
            pos, value = int(row["position"]), float(row[key])
            if (name not in scores or not 1 <= pos <= LENGTHS[name]
                    or pos in scores[name] or not 0 <= value <= limit):
                raise ValueError(f"Invalid or duplicate {key} at {name} {pos}")
            scores[name][pos] = value
    for name, values in scores.items():
        if len(values) != LENGTHS[name]:
            raise ValueError(f"Incomplete {key} for {name}")
    return scores


def intervals():
    covered = {name: set() for name in LENGTHS}
    with (HERE / "gin_intervals.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            name = row["protein"]
            start, end = int(row["start"]), int(row["end"])
            if not 1 <= start <= end <= LENGTHS[name]:
                raise ValueError(f"Invalid GIN interval for {name}")
            covered[name].update(range(start, end + 1))
    return covered


def longest(positions):
    """All tied longest consecutive runs in one-based inclusive coordinates."""
    groups = itertools.groupby(enumerate(sorted(positions)), lambda v: v[1] - v[0])
    runs = [[p for _, p in group] for _, group in groups]
    width = max(map(len, runs), default=0)
    return " | ".join(f"{r[0]}-{r[-1]}" for r in runs if len(r) == width)


def compare(af, dr, cutoff, threshold):
    if af.keys() != dr.keys():
        raise ValueError("Position mismatch")
    low = {i for i, v in af.items() if v < cutoff}
    high = {i for i, v in dr.items() if v > threshold}
    return low - high, high - low, low & high, af.keys() - (low | high)


def reports(atlas):
    af = read_scores(atlas, atlas=True)
    dr = read_scores(HERE / "dr_scores.csv")
    gin = intervals()
    summary, sensitivity = [], []
    for name, n in LENGTHS.items():
        for cutoff, threshold in GRID:
            a, b, both, neither = compare(af[name], dr[name], cutoff, threshold)
            count = len(a) + len(b)
            row = dict(protein=name, n=n, plddt_lt=cutoff, dr_gt=threshold,
                       low_plddt_only=len(a), high_dr_only=len(b),
                       both=len(both), neither=len(neither), discordant=count,
                       discordant_pct=f"{100 * count / n:.2f}")
            sensitivity.append(dict(row, longest_low_plddt_only=longest(a),
                                    tdp_321_330_low_only=len(a & set(range(321, 331)))
                                    if name == "TDP-43" else ""))
            if (cutoff, threshold) == (70, 0.5):
                summary.append(dict(row, gin_positions=len(gin[name]),
                                    discordant_in_gin=len((a | b) & gin[name])))
    return {"summary.csv": summary, "sensitivity.csv": sensitivity}


def serialize(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas", type=Path, help="Path to the atlas results/residues.csv")
    parser.add_argument("--check", action="store_true", help="Compare saved reports without writing")
    args = parser.parse_args()
    for filename, rows in reports(args.atlas).items():
        path, data = HERE / filename, serialize(rows)
        if args.check:
            if path.read_bytes() != data:
                raise SystemExit(f"Report differs: {filename}")
        else:
            path.write_bytes(data)
        print(f"{filename}: {len(rows)} rows")


if __name__ == "__main__":
    main()
