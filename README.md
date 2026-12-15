Code and data to reproduce the computational results in *Causal Regularization for Robust Prediction*.

<!--
## Reproduce the results

The scripts use standard R packages and were tested with R 4.6.1. The input
data are included. See the [data sources](data/README.md) and
[variable descriptions](data/data_dictionary.md).

Run any of the following commands from the repository root.

```sh
Rscript --vanilla code/run_all.R simulations
Rscript --vanilla code/run_all.R rna
Rscript --vanilla code/run_all.R chamber
```

To run all three analyses, use `Rscript --vanilla code/run_all.R`. The scripts
print numerical results and save plots under `output/`.

## From the manuscript to the code

The paths below are relative to `output/`. For Figures 2–5, panel (b) shows
the coefficient paths and panel (c) shows the cross-validation criterion.

| Section | Figure or table | R script | Output |
| --- | --- | --- | --- |
| 2.6.1 | Figure 2b–c · Hidden confounding | [example_2_6_1.R](code/simulations/example_2_6_1.R) | `simulations/figure_02_b.pdf`, `simulations/figure_02_c.pdf` |
| 2.6.2 | Figure 3b–c · Different response mechanisms | [example_2_6_2.R](code/simulations/example_2_6_2.R) | `simulations/figure_03_b.pdf`, `simulations/figure_03_c.pdf` |
| 3.3.1 | Figure 4b–c · Aligned additive shifts | [example_3_3_1.R](code/simulations/example_3_3_1.R) | `simulations/figure_04_b.pdf`, `simulations/figure_04_c.pdf` |
| 3.3.2 | Figure 5b–c · Heteroskedastic structural causal model | [example_3_3_2.R](code/simulations/example_3_3_2.R) | [`simulations/figure_05_b.pdf`](output/simulations/figure_05_b.pdf), [`simulations/figure_05_c.pdf`](output/simulations/figure_05_c.pdf) |
| 3.4 | Figure 6b · Comparison with anchor regression | [example_4_anchor_regression.R](code/simulations/example_4_anchor_regression.R) | `simulations/figure_06.pdf` |
| 4.1 | Figure 7 · RPE1 single-cell perturbations | [run_gene_analysis.R](code/run_gene_analysis.R) | [`rna/rpe_OLS_minus_CR_MSE_histogram_n100_alternative_n2.pdf`](output/rna/rpe_OLS_minus_CR_MSE_histogram_n100_alternative_n2.pdf) |
| 4.2 | Figure 8(b) · Causal Chamber classification results | [run_chamber.R](code/run_chamber.R) | `figure_08_b.csv` |

The manuscript contains the conceptual diagram in Figure 1 (Section 2.3) and
the causal graphs in Figure 8(a) and panels (a) of Figures 2–6. The simulation
scripts implement the models shown in the latter panels.

## Figure 5 · Heteroskedastic structural causal model

Run `Rscript --vanilla code/simulations/example_3_3_2.R` to generate both
panels and print the risks for Example 3. Each environment has 1,000
observations. As in Figure 5a, X₁ follows Beta(a, b), Y given X₁ follows
Beta(X₁, 1 − X₁), and X₂ given Y follows Beta(κY², κ(1 − Y²)).

| Environment | a | b | κ | Population risk at (1, 0) | Empirical risk at (1, 0) |
| --- | ---: | ---: | ---: | ---: | ---: |
| e₁ | 3 | 1 | 1 | 3/40 ≈ 0.0750 | 0.0764 |
| e₂ | 4 | 10 | 4 | 2/21 ≈ 0.0952 | 0.0972 |

At the causal coefficient (1, 0), the squared prediction error is (Y − X₁)².
Its expectation depends only on a and b. The script checks the constraint
in (9) and the population risk in (10). The signed population risk
difference (e₁ minus e₂) is −17/840. Figure 5c shows the convexified
cross-validation criterion.

After sourcing the script in R, use `fit$risks_cp` for the table,
`fit$risk_delta_cp` for the signed differences and `fit$empirical_risk_path`
for the in-sample MSE of each fitted predictor in Figure 5b.

Five-fold cross-validation selects γ = 161.4 by minimizing the average
held-out convexified risk difference over the grid from 0 to 200 in steps
of 0.1. The logarithmic axes show only positive values. The grid includes
γ = 0 for pooled OLS. The shaded bands show pointwise 95% intervals from
500 Monte Carlo repetitions.

## Figure 7 · RPE1 gene expression

The [histogram](output/rna/rpe_OLS_minus_CR_MSE_histogram_n100_alternative_n2.pdf)
shows the difference in test MSE (OLS minus CR) for 417 test environments
using 100 cells per training group. The horizontal axis uses a signed log
transformation. Values to the right of zero indicate lower MSE for CR.
With γ = 0.28, CR has lower MSE in 322 of the 417 environments.
-->
