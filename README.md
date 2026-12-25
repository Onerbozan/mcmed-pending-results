# Pending test results and ED disposition (MC-MED): analysis code

Analysis code (v13) for a study of pending laboratory and imaging results and the rate of emergency department disposition decisions.

**No patient-level data are included.** The analysis used the copy of MC-MED provided by [Nightingale Open Science](https://docs.ngsci.org/datasets/mcmed-stanford-multi/) (doi:10.48815/N57P4G). Request access under your own name, accept its user terms, and place `visits`, `labs`, `rads`, `orders` and `pmh` in one folder.

## Environment variables

- `MCMED_DIR`: folder with the raw CSV files
- `CACHE`: intermediate files. These contain patient-level data; do not share them.
- `OUT`: aggregated outputs

## Order of execution

Run everything from the repository root.

1. `python code/01_prep.py`: cohort, covariates, chief-complaint classes, pre-visit CCS count, data audit
2. `python code/02_events.py`: ordered/pending states, exposure scenarios, Tables 1 and 2, negative turnaround times
3. `python code/02b_first_visit.py`: first visit of each patient
4. `NC=2 Rscript code/03_run.R`: multiple imputation and 180 Cox models (`03a_helpers.R`: functions, `03b_models.R`: model list)
5. `python code/04_landmark.py`: landmark analysis
6. `Rscript code/05_pool.R`: Rubin pooling, linearity tests, period interaction, event counts by state
7. `Rscript code/06_ph.R 0` (repeat for 0 to 4): Schoenfeld tests
8. `python code/07_figures.py`: Figure 2
9. `python code/02c_order_ties.py`: alternative coding of orders entered in the same minute as the decision
10. `NC=2 Rscript code/08_mi_sensitivity.R`, then `Rscript code/08b_mi_pool.R`: period, interaction and sensitivity models in all 10 imputed datasets, pooled with Rubin's rules. The manuscript reports these instead of the single-imputation estimates from step 4.
11. `Rscript code/09_fitter_validation.R`: comparison of `cox_fast` with `survival::coxph` in the five primary models

## Software

R 4.5.3 (survival 3.8.9, mice), Python 3.10.12 (polars 2.0.0, numpy, matplotlib). Random seed: 20261225.

`cox_fast` in `03a_helpers.R` is the same estimator as `coxph(..., ties = "efron", cluster = pid)`.
