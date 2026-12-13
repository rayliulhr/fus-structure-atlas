# Does the RNA-only fold fit the FUS-bound structure?

Ten of the 11 base pairs in the minimum free energy (MFE) fold meet a simple distance criterion in every model of [PDB 6SNJ](https://www.rcsb.org/structure/6SNJ). The exception is C101–G106. Its predicted pairing probability is 0.654378, yet the C101 N3 and G106 N1 atoms are 20.70–22.56 Å apart in the bound structures. The [original study, Fig. 3f and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7733473/) reports that G106 stacks against FUS F288.

## What the comparison measures

The [28-nucleotide U1 stem-loop III construct](https://bmrb.io/data_library/summary/index.php?bmrbId=34427) corresponds to chain B, author positions 91–118. Add 90 to each one-based RNAfold index. The prediction describes this fragment in isolation. The deposited models include a FUS fragment. Their shared NMR restraints include RNA base pairing. The count measures geometric compatibility. It cannot establish prediction accuracy, independent replication, or whether FUS broke a pair.

For each predicted pair, all expected Watson-Crick donor–acceptor heavy-atom distances must be at most 3.5 Å in a model. The contacts are G N1–C N3, G O6–C N4, G N2–C O2, A N1–U N3 and A N6–U O4. The counts are unchanged at 3.4 and 3.6 Å. This screen omits angles and noncanonical interactions. The CSV lists the central nitrogen distance range separately from the all-contact counts.

## Reproduce the coordinate comparison

Use Python 3.9+ and the unmodified [6SNJ.pdb](https://files.rcsb.org/download/6SNJ.pdb). From this directory, run

```sh
python3 -B compare.py /path/to/6SNJ.pdb > regenerated.csv
python3 -B test_compare.py /path/to/6SNJ.pdb
```

The script checks the file hash, all 18 model sequences and the MFE pair mapping. The tests compare freshly generated rows with `comparison.csv`. No network requests or packages are required after downloading the PDB.

`prediction.json` preserves the RNA sequence, MFE fold (−12.5 kcal/mol), its predicted ensemble frequency (0.582025), and the marginal probabilities of its 11 pairs. The frequency refers to the entire fold. Each marginal sums over all predicted folds containing a particular pair. These are model estimates. The comparison uses saved results and does not rerun RNAfold. The hosted software version is unspecified.

## Sources and reuse

[Neurosnap Inc. (2022), RNAfold | ViennaRNA](https://neurosnap.ai/service/RNAfold%20%7C%20ViennaRNA) provided the prediction. See the [ViennaRNA method](https://doi.org/10.1186/1748-7188-6-26) and [RNAfold documentation](https://viennarna.readthedocs.io/latest/usage/tutorial/RNAfold.html). AI assisted with analysis, code and writing.

These prediction data and derived results are shared for academic use under the [Neurosnap terms, section 4](https://neurosnap.ai/terms). Cite the platform and original methods when using these results publicly. A source code license does not grant commercial rights to these data or derivatives.
