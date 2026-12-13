# Where do the predictions diverge?

Two small comparisons grew out of a question from my [work on FUS and poly(ADP-ribose)](https://pubmed.ncbi.nlm.nih.gov/40631075/). How much context is lost when I look at a single predicted structure? Here I use public data on RNA and RNA-binding proteins. These comparisons do not measure a response to PAR or test the mechanism of condensation.

[Explore the two comparisons](https://hongruiliu.org/ai.html#prediction-context) · [中文交互图](https://hongruiliu.org/ai-zh.html#prediction-context) · [RNA analysis](rna/) · [Protein analysis](proteins/)

![On the left, one of eleven predicted base pairs is far apart in all FUS-bound models. On the right, the fraction of residues receiving only one flag changes when the confidence cutoff changes.](comparison.svg)

## An RNA base pair that does not fit

RNAfold predicts 11 pairs in the isolated 28-nucleotide U1 fragment. The nitrogen atoms at C101 and G106 are **20.70 to 22.56 Å apart** in the 18 models of [6SNJ](https://www.rcsb.org/structure/6SNJ). In the original [NMR study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7733473/), G106 stacks against FUS F288. The other ten pairs meet a simple contact-distance rule in all 18 models. The RNA stem was restrained in the structure calculation, and the models share restraints. These comparisons cannot establish how the RNA changed on binding. [Inspect all 11 pairs](rna/comparison.csv).

## Does the FUS example generalize?

For each protein, I counted the positions with exactly one of two flags, pLDDT below 70 and DR-BERT above 0.5. The result is **13/526 for FUS, 59/414 for TDP-43 and 7/372 for hnRNPA1**. At a pLDDT cutoff of 50, FUS moves slightly ahead of TDP-43 by percentage. Neither flag supplies a reference label for the other.

The longest continuous stretch of low confidence without a high disorder score in TDP-43 runs from 314 to 336. It includes a [transient helix reported at 321 to 330](https://pmc.ncbi.nlm.nih.gov/articles/PMC5014597/). This is a retrospective observation. Neither score estimates how frequently the helix forms. [Change the cutoffs](proteins/sensitivity.csv).

## Reproduce and interpret

The [RNA](rna/) and [protein](proteins/) folders contain the data, analysis instructions, and checks. The [figure script](figure.py) reads both output tables using only the Python standard library. Run `python3 figure.py` in this directory. The two panels use different units and denominators. The percentage bars share a 0 to 16% scale across the two displayed cutoffs.

The analysis uses saved predictions from [Neurosnap Inc. (2022)](https://neurosnap.ai/) with [RNAfold](https://doi.org/10.1186/1748-7188-6-26), [DR-BERT](https://doi.org/10.1016/j.str.2024.04.010) and published [GIN annotations](https://www.cell.com/cell/fulltext/S0092-8674(25)01191-2). See the [atlas sources](../README.md#sources-and-attribution) for public protein sequences and AlphaFold DB attribution. AI assisted with the code, analysis, checks, and writing. The repository's MIT license covers original software. It does not grant commercial rights to the Neurosnap outputs or derivatives. Retain attribution and see [Neurosnap terms, section 4](https://neurosnap.ai/terms).
