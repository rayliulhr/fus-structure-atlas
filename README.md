# Experimental coverage and AlphaFold confidence in three human RNA-binding proteins

How much of FUS has appeared in an experimental structure? The answer depends on what we count. In [PDB 5YVG](https://www.rcsb.org/structure/5YVG), both FUS chains map to all 526 canonical positions. Only 18 positions have coordinates across those chains. Pooling all 23 FUS entries brings that number to 304.

This independent, AI-assisted analysis compares human FUS, TDP-43 and hnRNPA1 using public data retrieved on 6 December 2026. AI helped write the code, checks, figure and explanation. The project reuses existing experiments and predictions. It makes no clinical predictions.

[View the three RNA complexes and reproduce the illustrations](illustrations/) · [Vector figure](results/atlas.svg) · [Per-residue data](results/residues.csv) · [Summary](results/summary.csv) · [Sensitivity checks](results/sensitivity.csv)

![Green bars mark observed PDB positions. The orange line shows AlphaFold confidence along each protein. Many observed positions score below 70.](results/atlas.svg)

## Where do predictions diverge?

In the isolated U1 RNA fragment, RNAfold predicts a C101–G106 pair. In the FUS-bound structure, the two central nitrogen atoms are over 20 Å apart. A second comparison follows 1,312 positions in three proteins to ask how often low AlphaFold confidence and a high disorder score point to different places.

[See the two analyses, data, tests and reuse terms](prediction-context/) · [Explore the figures](https://hongruiliu.org/ai.html#prediction-context)

## What overlaps?

Each denominator is the full canonical human protein. An observed position has coordinates in at least one mapped experimental PDB chain. AlphaFold's pLDDT is a local confidence score from 0 to 100. We use 70 as a descriptive cutoff and keep the continuous score for every position.

| Protein | Length | PDB entries | Observed | pLDDT ≥ 70 | Both | Observed below 70 | Neither |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [FUS](https://www.uniprot.org/uniprotkb/P35637/entry) | 526 | 23 | 304 (57.8%) | 122 (23.2%) | 122 | 182 | 222 |
| [TDP-43](https://www.uniprot.org/uniprotkb/Q13148/entry) | 414 | 44 | 412 (99.5%) | 217 (52.4%) | 217 | 195 | 2 |
| [hnRNPA1](https://www.uniprot.org/uniprotkb/P09651/entry) | 372 | 73 | 268 (72.0%) | 181 (48.7%) | 181 | 87 | 104 |

Across these three proteins, every position scoring at least 70 appears in some experimental structure. The converse frequently fails. In FUS, for example, 182 of 304 observed positions score below 70 in the full-length monomer model.

TDP-43 illustrates why coverage needs context. Its largest single chain covers 168 positions. The pooled set reaches 412 because the entries cover different regions. The largest single chains for FUS and hnRNPA1 cover 131 and 195 positions, respectively.

## How much does the definition matter?

Each row below changes one rule. Counts show the number of positions meeting **both** criteria divided by the number meeting the confidence cutoff. The default denominator in the main table remains full protein length.

| Rule | FUS | TDP-43 | hnRNPA1 |
| --- | ---: | ---: | ---: |
| Any entry, pLDDT ≥ 70 | 122/122 | 217/217 | 181/181 |
| Lower the cutoff to 50 | 158/168 | 258/258 | 189/197 |
| Raise the cutoff to 90 | 46/46 | 4/4 | 154/154 |
| Require at least two distinct PDB IDs | 90/122 | 215/217 | 181/181 |
| Keep chains with at least 30 observed canonical positions | 120/122 | 217/217 | 181/181 |
| Exclude NMR entries | 2/122 | 159/217 | 181/181 |

The choice of experimental methods matters especially for FUS. Without NMR, observed coverage falls from 304 to 137 positions. Only two of those 137 reach 70 in the monomer model. This comparison describes which regions the remaining experiments sampled. Different PDB IDs can come from related experiments.

## What the comparison can tell us

Coverage records where investigators deposited coordinates. The union includes fragments, complexes, altered constructs, assemblies and NMR ensembles. A coordinate can represent one particular environment. Its presence alone says little about mobility, local precision or whether distant regions adopt the same arrangement in a cell. Gaps can reflect construct boundaries, missing coordinates or regions nobody has studied.

Low pLDDT can accompany flexibility, context-dependent structure or prediction uncertainty. Neither low confidence nor missing coverage establishes intrinsic disorder. A high score at an observed position does not establish agreement in three-dimensional geometry. No alignment of structures, independent model benchmark, disease mechanism or therapeutic effect is inferred here. The proteins were selected for biological interest. Neighboring positions and related deposits share information.

## How positions were counted

1. Use the canonical records for P35637, Q13148 and P09651. UniProt entry versions are 253, 245 and 284, with sequence versions 1, 1 and 5. The 372-position hnRNPA1 denominator matters because some structures represent a shorter isoform. Keep canonical gaps.
2. Take experimental PDB IDs from each UniProt record. Check that the PDBe best-structures endpoint returns exactly the same set. Use that endpoint only for the ID list. All 140 entries contributed observed positions in this snapshot.
3. Read the 30 November 2026 PDBe SIFTS XML for each entry. Match each residue to the exact UniProt accession and check its canonical identity and bounds. Keep the mapped position if SIFTS does not annotate it as `Not_Observed` and the PDB residue identifier is present. Fail on ambiguous mappings or missing identifiers for purportedly observed residues. Preserve the canonical position of mapped substitutions. Never interpolate between segment endpoints.
4. Union positions over chains within each PDB ID, then across IDs. Count each canonical position once. A second check projects the [PDBe polymer coverage intervals](https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/5yvg) through the same residue mappings. Both observation definitions agreed for all 441 mapped chains. This is a consistency check using related PDBe data.
5. Use the full-length AlphaFold DB v6 monomer models created 1 August 2025. Check exact sequence equality and complete numbering. Read pLDDT from the confidence JSON. Verify every value against the corresponding Cα score in the AlphaFold model PDB file. Apply inclusive thresholds to those scores.

The snapshot retains one-based inclusive chain ranges, with every internal gap preserved. The `mapped` ranges include positions lacking coordinates. The `observed` ranges are the primary data. The per-residue table records the accession, canonical position, score, count of distinct covering PDB IDs and a binary observation flag. The sensitivity table includes all four mutually exclusive overlap categories.

## Reproduce the results

Use Python 3.10 or newer. The analysis and tests need only the standard library. Run these commands in the project directory.

```sh
python3 -m unittest -v
python3 analyze.py
```

The tests check gaps, missing coordinates, exact cutoffs, repeated chains, the frozen counts and byte-for-byte regeneration of the CSVs and SVG. The analysis checks [the snapshot digest](snapshot.sha256) and rebuilds `results/`. Use `--out another-directory` for a separate copy.

[The compact snapshot](snapshot.json) stores the retrieval time, accession and model identifiers, sequence digests, version metadata, scores and chain ranges. SHA-256 hashes cover the original source responses and uncompressed SIFTS XML. [The audit log](coverage_audit.csv) records chain counts and hashes of the separate polymer coverage responses. Substitute the lowercase PDB ID for `5yvg` in the endpoint above to retrieve another entry.

To examine a newer release, use fresh paths and network access.

```sh
python3 fetch.py refresh.json
python3 crosscheck.py refresh-audit.csv --input refresh.json
python3 analyze.py --input refresh.json --out refreshed
```

Both network scripts accept `--cache DIRECTORY`. Use a new directory for each retrieval and reuse it only within that retrieval. Upstream endpoints can change. A mismatch between releases or mapping checks warrants inspection. The offline snapshot preserves the inputs needed to reproduce these figures without relying on historical server responses.

## Sources and attribution

- Canonical annotations come from the [UniProt Consortium](https://www.uniprot.org/help/license). Canonical identifiers, versions and lengths were extracted for the comparison.
- Experimental structures come from [Protein Data Bank depositors and the wwPDB](https://www.wwpdb.org/). Residue mappings and observation annotations come from [PDBe and UniProt SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html), © EMBL-EBI, PDBe-UniProt. See [Dana and colleagues](https://doi.org/10.1093/nar/gky1114). Chain annotations were condensed into canonical ranges.
- AlphaFold DB models [AF-P35637-F1](https://alphafold.ebi.ac.uk/entry/P35637), [AF-Q13148-F1](https://alphafold.ebi.ac.uk/entry/Q13148) and [AF-P09651-F1](https://alphafold.ebi.ac.uk/entry/P09651) are provided by Google DeepMind and EMBL-EBI. AlphaFold data © 2021 DeepMind Technologies Limited, distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [database terms](https://alphafold.ebi.ac.uk/assets/License-Disclaimer.pdf), [Jumper and colleagues](https://doi.org/10.1038/s41586-021-03819-2) and [Varadi and colleagues](https://doi.org/10.1093/nar/gkad1011). The original scores were extracted, joined to experimental coverage, thresholded, summarized and replotted here.

These source terms apply to their respective data. The data providers have not endorsed this analysis.

The MIT license applies to original software. [Prediction data and derived figures](prediction-context/) from Neurosnap retain their [source terms](https://neurosnap.ai/terms), including academic-use and attribution requirements.
