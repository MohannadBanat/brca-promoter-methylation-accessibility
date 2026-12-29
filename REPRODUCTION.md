# Reproduction record

**29 December 2026.** Both analyses were re-run with `./run_all.sh breast`, `./run_all.sh pancan` and `./run_all.sh check`, starting from the processed inputs saved when the papers were written. Environment: Linux x86_64, Python 3.13.18 and the package versions in `requirements.txt`. The run took about 16 minutes.

## Result

All 37 result files (9 in `results/`, 28 in `pancan/results/`) came out byte-identical to the committed ones.

All six PNG figures were redrawn with pixel-identical images (the files themselves differ only outside the pixel data). `check` does not cover figures; this was compared separately.

| Published number | Re-run | Reproduced |
|---|---|---|
| Breast, accessibility alone: median CV-R² 19.6% | 0.1961 | Yes |
| Breast, methylation alone: median CV-R² 0.5% | 0.0054 | Yes |
| Nine cancer types, pooled gain from adding methylation to accessibility: −0.046 (95% CI −0.060 to −0.032) | −0.0459 (−0.0600 to −0.0318) | Yes |

The pre-specified consistency criterion (accessibility ahead in at least 8 of 9 types) is again not met: 7 of 9.

## Not checked

- **Download and preparation from raw data.** The `download` and `prepare` stages of `run_all.sh` were not run. The re-run therefore shows that the statistics follow from the processed inputs, not that the processed inputs follow from the raw files.
- **The archived Zenodo copies** were not compared with this repository.

## Inputs that were missing from the repository

A new user could not have run the nine-cancer analysis from the repository alone. These gaps are now filled:

- `HM450.hg38.mask.tsv.gz` was required but not downloaded. It is now fetched by `scripts/00_download_data.sh`, with its SHA-256 in `data/SHA256SUMS_downloads.txt`; the hash matches the one in the deviations log.
- `cohort_all3_primary.tsv` was described as an output of P00, which does not write it. `P00b_select_cohort.py` now builds it from the feasibility table, and its output is byte-identical to the file used for the paper.
- `atac_samples.tsv`, the input of P00, is now in `pancan/feasibility/`.
