"""Optional network audit against the separate PDBe polymer coverage endpoint."""

import argparse
import csv
import gzip
import json
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

from analyze import HERE
from fetch import check, get, runs, sha


def audit(job):
    acc, code, entry, cache = job
    raw, _ = get(entry["source"]["url"], cache)
    xml = gzip.decompress(raw)
    check(
        sha(xml) == entry["xml_sha256"],
        (code, "SIFTS XML has changed. Audit the matching release."),
    )
    root = ET.fromstring(xml)
    url = f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/{code}"
    raw, source = get(url, cache)
    ranges = {}
    for mol in json.loads(raw)[code]["molecules"]:
        for chain in mol["chains"]:
            key = chain["struct_asym_id"]
            ranges[key] = [
                (r["start"]["residue_number"], r["end"]["residue_number"])
                for r in chain["observed"]
            ]
    seen = {c: set() for c in entry["chains"]}
    for segment in root.iterfind(".//{*}segment"):
        asym = segment.get("segId").split("_")[1]
        for res in segment.iterfind(".//{*}residue"):
            refs = res.findall("{*}crossRefDb")
            matched = [
                r
                for r in refs
                if r.get("dbSource") == "UniProt" and r.get("dbAccessionId") == acc
            ]
            if not matched:
                continue
            pos = int(res.get("dbResNum"))
            auth = next(r.get("dbChainId") for r in refs if r.get("dbSource") == "PDB")
            if any(lo <= pos <= hi for lo, hi in ranges[asym]):
                seen[auth].add(int(matched[0].get("dbResNum")))
    for c, values in seen.items():
        check(
            runs(values) == entry["chains"][c]["observed"],
            (code, c, runs(values), entry["chains"][c]["observed"]),
        )
    return [acc, code, len(seen), source["sha256"]]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path, help="New CSV path for retrieval hashes")
    p.add_argument("--input", type=Path, default=HERE / "snapshot.json")
    p.add_argument(
        "--cache", type=Path, help="Reuse a matching fetch.py retrieval cache"
    )
    args = p.parse_args()
    if args.cache:
        args.cache.mkdir(exist_ok=True, parents=True)
    s = json.loads(args.input.read_bytes())
    jobs = [
        (a, c, e, args.cache)
        for a, t in s["targets"].items()
        for c, e in t["entries"].items()
    ]
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(audit, jobs))
    date = datetime.now(timezone.utc).date().isoformat()
    with args.output.open("x", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "accession",
                "pdb_id",
                "chains_checked",
                "pdbe_response_sha256",
                "checked_utc",
            ]
        )
        w.writerows(row + [date] for row in rows)
    print(len(rows), "entries and", sum(r[2] for r in rows), "chains agree")


if __name__ == "__main__":
    main()
