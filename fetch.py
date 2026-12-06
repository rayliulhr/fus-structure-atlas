"""Rebuild the compact public-data snapshot. Normal analysis needs no network."""

import argparse
import gzip
import hashlib
import json
import time
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

TARGETS = {"P35637": "FUS", "Q13148": "TDP-43", "P09651": "hnRNPA1"}
HERE = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def get(url, cache):
    path = cache / sha(url.encode()) if cache else None
    if path and path.exists():
        raw = path.read_bytes()
    else:
        for i in range(4):
            try:
                with urllib.request.urlopen(url, timeout=75) as resp:
                    raw = resp.read()
                break
            except OSError:
                if i == 3:
                    raise
                time.sleep(2**i)
        if path:
            path.write_bytes(raw)
    return raw, {"url": url, "sha256": sha(raw)}


def runs(values):
    out = []
    for n in sorted(set(values)):
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return out


def parse(xml, code, acc, seq):
    root = ET.fromstring(xml)
    check(root.get("dbAccessionId", "").lower() == code, code)
    mapped, observed = defaultdict(set), defaultdict(set)
    for res in root.iterfind(".//{*}residue"):
        refs = res.findall("{*}crossRefDb")
        matches = [
            r
            for r in refs
            if r.get("dbSource") == "UniProt" and r.get("dbAccessionId") == acc
        ]
        if not matches:
            continue
        pdb = [
            r
            for r in refs
            if r.get("dbSource") == "PDB" and r.get("dbAccessionId", "").lower() == code
        ]
        check(len(pdb) == len(matches) == 1, (code, "ambiguous mapping"))
        n = int(matches[0].get("dbResNum"))
        check(
            1 <= n <= len(seq) and matches[0].get("dbResName") == seq[n - 1],
            (code, n, "canonical mismatch"),
        )
        chain = pdb[0].get("dbChainId")
        check(chain is not None, (code, "missing chain"))
        mapped[chain].add(n)
        missing = any(
            (x.text or "").strip() == "Not_Observed"
            for x in res.findall("{*}residueDetail")
        )
        number = (pdb[0].get("dbResNum") or "").strip().lower()
        if not missing:
            check(
                number not in {"", "null", ".", "?"},
                (code, n, "missing PDB identifier"),
            )
            observed[chain].add(n)
    check(mapped, (code, acc, "no mapped residues"))
    return root.get("date"), {
        c: {"mapped": runs(mapped[c]), "observed": runs(observed[c])}
        for c in sorted(mapped)
    }


def fetch_target(acc, name, cache):
    sources = {}

    def read(key, url):
        raw, sources[key] = get(url, cache)
        return json.loads(raw)

    un = read("uniprot", f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    seq = un["sequence"]["value"]
    check(un["primaryAccession"] == acc and un["organism"]["taxonId"] == 9606, acc)
    check(len(seq) == un["sequence"]["length"], acc)
    methods = {
        x["id"].lower(): next(
            p["value"] for p in x["properties"] if p["key"] == "Method"
        )
        for x in un["uniProtKBCrossReferences"]
        if x["database"] == "PDB"
    }
    pdbe = read(
        "pdbe", f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{acc}"
    )[acc]
    check(
        {x["pdb_id"].lower() for x in pdbe} == set(methods),
        (acc, "PDBe and UniProt PDB lists differ. Reconcile releases before updating."),
    )
    models = read("afdb", f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    (af,) = [m for m in models if m["entryId"] == f"AF-{acc}-F1"]
    check(
        af["sequence"] == seq
        and af["sequenceStart"] == 1
        and af["sequenceEnd"] == len(seq),
        (acc, "AFDB alignment"),
    )
    conf = read("scores", af["plddtDocUrl"])
    check(conf["residueNumber"] == list(range(1, len(seq) + 1)), acc)
    scores = conf["confidenceScore"]
    check(len(scores) == len(seq) and all(0 <= s <= 100 for s in scores), acc)
    # Compare scores directly. The API's global summary need not equal the mean of the rounded file.
    pdb, sources["model_pdb"] = get(af["pdbUrl"], cache)
    ca = [
        (int(x[22:26]), float(x[60:66]))
        for x in pdb.decode().splitlines()
        if x.startswith("ATOM  ") and x[12:16].strip() == "CA"
    ]
    check(
        ca == list(enumerate(scores, 1)), (acc, "confidence file disagrees with model")
    )

    def entry(code):
        raw, source = get(
            f"https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/{code}.xml.gz", cache
        )
        xml = gzip.decompress(raw)
        date, chains = parse(xml, code, acc, seq)
        return code, {
            "method": methods[code],
            "sifts_date": date,
            "source": source,
            "xml_sha256": sha(xml),
            "chains": chains,
        }

    with ThreadPoolExecutor(4) as pool:
        entries = dict(pool.map(entry, sorted(methods)))
    print(name, len(entries), "entries", flush=True)
    return {
        "name": name,
        "length": len(seq),
        "sequence_sha256": sha(seq.encode()),
        "uniprot_audit": un["entryAudit"],
        "model": af["entryId"],
        "version": af["latestVersion"],
        "model_created": af["modelCreatedDate"],
        "sources": sources,
        "plddt": scores,
        "entries": entries,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="New snapshot path, e.g. refresh.json"
    )
    parser.add_argument(
        "--cache",
        type=Path,
        help="Optional empty scratch directory. Reuse only to resume the same retrieval.",
    )
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a new output path to preserve the pinned snapshot.")
    if args.cache:
        args.cache.mkdir(exist_ok=True, parents=True)
    targets = {a: fetch_target(a, n, args.cache) for a, n in TARGETS.items()}
    date = datetime.now(timezone.utc).isoformat(timespec="seconds")
    with args.output.open("x") as f:
        json.dump(
            {"schema": 1, "retrieved_utc": date, "targets": targets},
            f,
            separators=(",", ":"),
        )
        f.write("\n")


if __name__ == "__main__":
    main()
