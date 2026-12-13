"""Compare the saved RNAfold pairs with chain B in PDB 6SNJ. Python 3.9+."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
CUTOFFS = (3.4, 3.5, 3.6)
# First contact is the central ring nitrogen pair. Check all contacts.
CONTACTS = {
    "GC": (("N1", "N3"), ("O6", "N4"), ("N2", "O2")),
    "AU": (("N1", "N3"), ("N6", "O4")),
}
CONTACTS.update({k[::-1]: tuple((b, a) for a, b in v) for k, v in CONTACTS.items()})


def check_prediction(data):
    seq = data["sequence"]
    structure = data["dot_bracket"]
    if len(seq) != 28 or len(structure) != 28 or set(seq) - set("AUCG"):
        raise ValueError("Expected the 28-nucleotide RNA and its dot-bracket structure")
    stack, pairs = [], []
    for pos, symbol in enumerate(structure, 1):
        if symbol == "(":
            stack.append(pos)
        elif symbol == ")" and stack:
            pairs.append((stack.pop(), pos))
        elif symbol != ".":
            raise ValueError("Invalid dot-bracket structure")
    rows = data["pairs"]
    if stack or len(rows) != 11 or sorted(pairs) != [(i, j) for i, j, _ in rows]:
        raise ValueError("Pair list and dot-bracket structure disagree")
    for i, j, prob in rows:
        if not 0 <= prob <= 1 or seq[i - 1] + seq[j - 1] not in CONTACTS:
            raise ValueError("Expected a canonical pair and probability between 0 and 1")


def read_models(lines, data):
    """Check chain, author numbering and base identities in every model."""
    first = data["author_start"]
    expected = dict(enumerate(data["sequence"], first))
    if (data["pdb"], data["chain"], first, data["author_end"], data["models"]) != (
            "6SNJ", "B", 91, 118, 18):
        raise ValueError("Unexpected structure metadata")
    models = []
    model = None
    for line in lines:
        if line.startswith("MODEL "):
            if model is not None or int(line[10:14]) != len(models) + 1:
                raise ValueError("Unexpected model numbering")
            model = {}
        elif line.startswith("ATOM  ") and line[21] == data["chain"]:
            pos = int(line[22:26])
            if model is None or line[16] != " " or line[26] != " ":
                raise ValueError("Ambiguous coordinates")
            if expected.get(pos) != line[17:20].strip():
                raise ValueError(f"RNA sequence mismatch at B{pos}")
            atom = line[12:16].strip()
            atoms = model.setdefault(pos, {})
            xyz = tuple(float(line[k:k + 8]) for k in (30, 38, 46))
            if atom in atoms or not all(map(math.isfinite, xyz)):
                raise ValueError("Duplicate or invalid atom")
            atoms[atom] = xyz
        elif line.startswith("ENDMDL"):
            if model is None or model.keys() != expected.keys():
                raise ValueError("Incomplete RNA chain")
            models.append(model)
            model = None
    if model is not None or len(models) != data["models"]:
        raise ValueError("Expected 18 complete models")
    return models


def score_pair(models, left, right, bases):
    contacts = CONTACTS[bases]
    distances = [[math.dist(m[left][a], m[right][b]) for a, b in contacts] for m in models]
    central = [values[0] for values in distances]
    counts = [sum(max(values) <= c for values in distances) for c in CUTOFFS]
    return ("-".join(contacts[0]), f"{min(central):.4f}", f"{max(central):.4f}", *counts)


def compare(pdb_path, output):
    data = json.loads((ROOT / "prediction.json").read_text(encoding="utf-8"))
    check_prediction(data)
    raw = pdb_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != data["pdb_sha256"]:
        raise ValueError("6SNJ PDB bytes differ from the recorded download")
    models = read_models(raw.decode("ascii").splitlines(), data)
    rows = []
    for i, j, prob in data["pairs"]:
        left, right = i + 90, j + 90
        bases = data["sequence"][i - 1] + data["sequence"][j - 1]
        rows.append((i, j, left, right, bases, f"{prob:.6f}",
                     *score_pair(models, left, right, bases)))
    out = csv.writer(output, lineterminator="\n")
    out.writerow(["i", "j", "B_auth_i", "B_auth_j", "bases", "pair_probability",
                  "central_atoms", "central_min_A", "central_max_A",
                  *(f"compatible_models_{c:.1f}_A" for c in CUTOFFS)])
    out.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path, help="Path to the original 6SNJ.pdb")
    args = parser.parse_args()
    try:
        compare(args.pdb, sys.stdout)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
