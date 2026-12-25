# jaeger-bosten-2026-reproduction

# Reproduction and robustness checks of Jaeger & Bosten (2026)

Code and output for our reproduction report on:

Jaeger, B., & Bosten, M. (2026). The relation between attributions of mental capacities and moral standing across six diverse cultures. *Psychological Science, 37*(4), 243–254. https://doi.org/10.1177/09567976261425576

The report was prepared as part of the collaboration between the Institute for Replication and *Psychological Science*.

**Replicators:** Ensar Acem (Kadir Has University, ensar.acem@khas.edu.tr) and Ömer F. Ergün (Utrecht University, o.f.ergun@uu.nl)

## What is in this repository

| Path | Content |
|---|---|
| `robustness_all_checks.R` | All three robustness checks in one script |
| `results/` | CSV output written by the script (coefficients, contrasts, diagnostics, fit logs) |
| `report/Reproduction_Report_Jaeger_Bosten_2026_v2.pdf` | The reproduction report |
| `report/reproduction_log.html` | Detailed log of the computational reproduction and the checks |

## The three checks

1. **Comparing mind dimensions (H3a–H3c).** The authors’ z-test on absolute coefficients, without their covariance, compared with a signed contrast using the full variance-covariance matrix (Satterthwaite t-test).
2. **Random slopes.** For each sample and model, the first random-effects structure that converges and is not singular, in this order: maximal, zero-correlation, entity slopes only, participant slopes only.
3. **Leaving out one entity at a time.** The authors’ models refitted 14 times, each time without one of the 14 entities.

The checks were conceived after reading the article and the replication package and were not preregistered. The decision rule of each check was fixed before its results were seen, and every check that was run is reported.

## How to run

1. Download `data clean.csv` from the authors’ OSF repository: https://osf.io/gnbve/ (the data are not redistributed here).
2. Put it in the same folder as `robustness_all_checks.R` and set that folder as the working directory.
3. Run the script. Output goes to `results/`. Check 2 caches its model fits in `results/check2_cache/`, so a re-run is fast.

The original analyses can be reproduced with the authors’ own scripts on OSF.

**Software used:** R 4.5.2, lme4 1.1.37, lmerTest 3.2.1, tidyverse, rio. Running time: about 5 minutes for Check 2 and well under a minute for Check 3, plus a few minutes for Check 1.

## Main results

- All main results of the article reproduce from the raw and the analysis data (49 of 49 conclusions).
- Check 1 changes none of the 21 conclusions about differences between dimensions.
- Check 2 changes 6 of 49 conclusions: the sociomoral agency association (pooled sample and the Philippines) and the sentience > perceptual-cognitive agency difference in India, Italy, Nigeria and the Philippines.
- Check 3 changes 26 of 686 conclusions (3.8%), none for overall mind or sentience; dropping Siri accounts for 8.

## AI use

Claude (Anthropic) helped write, comment and tidy the R code, compare reproduced and published values, build the tables and proofread the text of the report. The replicators checked all code, output and text.

## Licence

Code: MIT. Report and documentation: CC BY 4.0.
