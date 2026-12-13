# When do low confidence and predicted disorder differ?

The FUS fragment in the [interactive comparison](https://hongruiliu.org/ai.html#fus-scores) contains three positions where AlphaFold has low local confidence and DR-BERT gives a low disorder score. Across all 526 positions of FUS, there are only four such cases. How often does this happen in two other RNA-binding proteins?

I compared two flags on each full-length chain. One marks **pLDDT below 70** in AlphaFold DB v6. The other marks **DR-BERT above 0.5**. A position counts as discordant when exactly one flag is set. The models address different questions, so this fraction does not measure errors.

| Protein | Low pLDDT only | High disorder score only | Either flag alone / length |
| --- | ---: | ---: | ---: |
| FUS | 4 | 9 | 13/526 (2.47%) |
| TDP-43 | 58 | 1 | 59/414 (14.25%) |
| hnRNPA1 | 2 | 5 | 7/372 (1.88%) |

## A closer look at TDP-43

At those cutoffs, the longest run with low pLDDT alone spans positions 314 to 336. Within it, [Conicella et al. (2016), Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5014597/) reported NMR evidence of a transient, partially populated helix at positions 321 to 330 in a predominantly disordered C-terminal fragment. The ten positions have pLDDT values of 53.53 to 58.88 and DR-BERT scores of 0.257 to 0.431. Neither score measures helix occupancy.

The apparent boundaries move. With pLDDT fixed at 70, changing the disorder cutoff from 0.5 to 0.4 splits the run and leaves nine of those ten positions flagged by low pLDDT alone. At 0.6 the run extends from 312 to 339. At pLDDT 50 and DR-BERT 0.5, none of the ten qualifies. Even the ordering changes. At that last setting the discordant fraction for FUS (10.08%) slightly exceeds TDP-43 (9.66%). These are exploratory comparisons of three selected proteins. The literature overlap is retrospective and cannot establish a physical boundary or independently validate either model.

## Reproduce the tables

From this folder, use Python 3.9 or later with the standard library.

```sh
python3 compare.py ../../results/residues.csv --check
python3 test_compare.py
```

Omit `--check` to regenerate [summary.csv](summary.csv) and [sensitivity.csv](sensitivity.csv). The latter covers five pLDDT cutoffs and three DR-BERT cutoffs per protein, including the longest runs and a count for the TDP-43 window. Coordinates are one-based and inclusive.

The analysis joins [archived DR-BERT scores](dr_scores.csv) by protein and position to the [atlas table](../../results/residues.csv). Before export, the canonical sequences for FUS (P35637), TDP-43 (Q13148) and hnRNPA1 (P09651) matched the SHA-256 digests in the [atlas snapshot](../../snapshot.json). The offline scripts reproduce the comparisons from saved scores. They do not rerun the prediction services.

For additional context, each of the eight [human GIN intervals](gin_intervals.csv) matched exactly once across the three sequences. The summary counts positions inside their union for each protein. These intervals come from a predicted disorder resource and serve only as annotations. Absence from an interval does not establish order.

## Sources and reuse

- [Neurosnap Inc. (2022)](https://neurosnap.ai/) provided the [DR-BERT scores](https://neurosnap.ai/service/DR-BERT) and [GIN lookup](https://neurosnap.ai/service/NARDINI%2B%20GIN%20IDR%20Grammar%20Analysis). See [Nambiar et al. (2024)](https://doi.org/10.1016/j.str.2024.04.010) and [Ruff et al. (2025)](https://doi.org/10.1016/j.cell.2025.10.019). These academic outputs and derivatives remain subject to [Neurosnap's terms, section 4](https://neurosnap.ai/terms), including attribution and commercial-use restrictions. Any code license applies separately.
- AlphaFold DB scores © 2021 DeepMind Technologies Limited, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Scores were joined, thresholded and summarized. See [atlas sources and attribution](../../README.md#sources-and-attribution) for the original data and UniProt records.
- AI assisted with implementation, checks and documentation. Only public proteins were used.
