# Generalized Causal Regularization

Code and data for the computational experiments in *Generalized Causal Regularization*.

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

| Section | Result | R script |
| --- | --- | --- |
| 2.6.1 | Figure 2b–c · Hidden confounding | [example_2_6_1.R](code/simulations/example_2_6_1.R) |
| 2.6.2 | Figure 3b–c · Different response mechanisms | [example_2_6_2.R](code/simulations/example_2_6_2.R) |
| 3.3.1 | Figure 4b–c · Aligned additive shifts | [example_3_3_1.R](code/simulations/example_3_3_1.R) |
| 3.3.2 | Figure 5b–c · Heteroskedastic structural causal model | [example_3_3_2.R](code/simulations/example_3_3_2.R) |
| 3.4 | Figure 6b · Comparison with anchor regression | [example_4_anchor_regression.R](code/simulations/example_4_anchor_regression.R) |
| 4.1 | Figure 7 · RPE1 single-cell perturbations | [run_gene_analysis.R](code/run_gene_analysis.R) |
| 4.2 | Table 1 · Causal Chamber | [run_chamber.R](code/run_chamber.R) |

## Figure 5 · Heteroskedastic structural causal model

Run `Rscript --vanilla code/simulations/example_3_3_2.R` to reproduce the
[coefficient paths](output/simulations/figure_05_b.pdf) and
[cross-validation criterion](output/simulations/figure_05_c.pdf).

Each environment has 1,000 observations. The distribution of X₁ is Beta(3, 1)
in the first environment and Beta(4, 10) in the second. In both environments,
Y given X₁ follows Beta(X₁, 1 − X₁). Given Y, X₂ follows a Beta distribution
with mean Y². Its concentration is 1 in the first environment and 4 in
the second.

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
