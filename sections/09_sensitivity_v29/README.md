# Section 9: Sensitivity analyses

Six analyses run on 9 December 2026, after the canonical run (commit d61125d)
and outside it. They read the intermediate files of that run and the replicate
phenotypes of Section 8, and change neither. Each one reproduced a canonical
value before its new numbers were read.

| Item | Question | Main tables in `results/` |
|--:|---|---|
| 1 | How many variants of the European scan used the Firth fallback, and how many chromosome X variants passed QC? | `item1_firth_count.tsv`, `item1_bim_chrom_counts.tsv` |
| 2 | What changes in the European scan without sex and age? | `item2_lambda.tsv`, `item2_causal_variants.tsv` |
| 3 | Does the credible set depend on the prior variance (0.04, 0.1, 0.2)? | `item3_abf_summary.tsv`, `item3b_replicates_abf_summary.tsv` |
| 4 | Are the generative parameters recovered when the acceptance fit includes the ancestry-group intercepts? | `item4_released_refit.tsv`, `item4_replicates_summary.tsv`, `item4_acceptance_rate.tsv` |
| 5 | Do tied event times explain the inflation of the Cox scan? | `item5_ties_summary.tsv` |
| 8 | Do local clusters of variants drive any of the first ten components? | `item8_clusters.tsv`, `item8_top20_loadings.tsv` |

Items keep the numbers of the working list they come from; 6 and 7 were not run.

- `scripts/`: the scripts as they were run, and their driver.
- `logs/`: one log per item.
- `MANIFEST_v29_reruns.txt`: MD5 of every input file and software versions.
- Genome-wide and per-variant outputs are not in git. The scripts regenerate them.

13q22.1 is a causal locus only in the replicates of Section 8. In the released
phenotype it is a null locus, and the tables of items 2 and 3 label it as such.

## Run

```bash
bash sections/09_sensitivity_v29/run.sh
```

It takes about three minutes and needs a complete canonical run in `results/`.
