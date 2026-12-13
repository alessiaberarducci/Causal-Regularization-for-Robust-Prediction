# Source this file to print the RPE1 results and save Figure 7 in output/rna/.
paper_root <- local({
  # Rscript supplies --file. When source() is nested, use the innermost source file.
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script <- if (length(file_arg)) sub("^--file=", "", file_arg[1L]) else "code/run_gene_analysis.R"
  # R may encode spaces in --file as ~+~.
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  for (i in rev(seq_len(sys.nframe()))) {
    caller <- sys.function(i)
    if (identical(caller, base::source) || identical(caller, base::sys.source)) {
      frame <- sys.frame(i)
      path <- if (identical(caller, base::source)) frame$ofile else frame$file
      if (is.character(path) && length(path) == 1L) {
        script <- if (isTRUE(frame$chdir)) basename(path) else path
        break
      }
    }
  }
  dirname(dirname(normalizePath(script, mustWork = TRUE)))
})

first_training <- "non-targeting"
second_training <- c(
  "ENSG00000133112", "ENSG00000075624",
  "ENSG00000187514", "ENSG00000067225"
)

sample_sizes <- c(850L, 650L, 500L, 250L, 150L, 100L)
# Cgamma membership uses lambda_min(M_gamma - M_e) >= -membership_tolerance.
# The paper uses 0.05. Set this to 0 for the exact nonnegative criterion.
membership_tolerance <- 0.05
print_environment_details <- FALSE  # Set TRUE to also print the individual test environments.

environment_column <- "interventions"
observed_genes <- c(
  "ENSG00000187514", "ENSG00000075624", "ENSG00000147604",
  "ENSG00000110700", "ENSG00000172757", "ENSG00000133112",
  "ENSG00000067225", "ENSG00000108518", "ENSG00000125691",
  "ENSG00000173812"
)
target_gene <- "ENSG00000173812"
predictor_genes <- setdiff(observed_genes, target_gene)
control_environment <- "non-targeting"

source(file.path(paper_root, "code/functions/datautil.R"), local = TRUE)
source(file.path(paper_root, "code/functions/cd.R"), local = TRUE)
source(file.path(paper_root, "code/functions/ols.R"), local = TRUE)
source(file.path(paper_root, "code/functions/measurements.R"), local = TRUE)
source(file.path(paper_root, "code/functions/cross_valid_fun_n.R"), local = TRUE)
source(file.path(paper_root, "code/functions/rpe_robust_functions.R"), local = TRUE)
source(file.path(paper_root, "code/functions/visualizations.R"), local = TRUE)

dat <- read.csv(file.path(paper_root, "data/dataset_rpe.csv"), check.names = FALSE)
rna_output_directory <- file.path(paper_root, "output", "rna")
dat <- filter_environments(dat, environment_column, minimum_cells = 100)
available_environments <- unique(as.character(dat[[environment_column]]))

training_interventions <- c(first_training, second_training)

training <- make_two_environment_data(
  dat, environment_column, first_training, second_training,
  predictor_genes, target_gene
)
full_training <- training$data

test_environments <- setdiff(
  available_environments,
  c(training_interventions, target_gene, control_environment, "excluded")
)

experiment_results <- compare_rpe_subsamples(
  full_training, dat, test_environments, environment_column, predictor_genes,
  target_gene, sample_sizes, membership_tolerance
)
combined_results <- do.call(
  rbind, lapply(experiment_results, function(result) result$data)
)
row.names(combined_results) <- NULL
combined_worst_risks <- do.call(
  rbind, lapply(experiment_results, function(result) result$worst_risk)
)
row.names(combined_worst_risks) <- NULL

summary_table <- summarize_rpe_subsamples(experiment_results)
# Eigenvalues of the joint predictor-response moments for each training sample ----
# M_plus = M_1 + M_2; M_gamma = (M_plus + gamma_cv * M_delta_plus) / 2.
training_eigenvalues <- do.call(rbind, lapply(experiment_results, function(fit) {
  data.frame(
    n1 = fit$sample_size_e, n2 = fit$sample_size_o, gamma_cv = fit$gamma_cv,
    rank_ascending = seq_along(fit$eigenvalues_Mplus),
    lambda_Mplus = fit$eigenvalues_Mplus,
    lambda_Mgamma = fit$eigenvalues_Mgamma
  )
}))
row.names(training_eigenvalues) <- NULL
# Test-environment comparisons at the gamma selected for each training sample ----
environment_eigenvalues <- data.frame(
  n1 = combined_results$sample_size_e,
  n2 = combined_results$sample_size_o,
  gamma_cv = combined_results$gamma_cv,
  environment = combined_results$environment,
  n_cells = combined_results$n_cells,
  lambda_max_Me = combined_results$lambda_max_Me,
  lambda_min_Mgamma = combined_results$lambda_min_Mgamma,
  max_Me_below_min_Mgamma = combined_results$max_Me_below_min_Mgamma,
  lambda_min_Mgamma_minus_Me = combined_results$minimum_eigenvalue_Cgamma,
  tolerance = membership_tolerance,
  in_Cgamma_zero = combined_results$in_Cgamma_zero,
  in_Cgamma_selected = combined_results$in_Cgamma,
  MSE_OLS_minus_CV = combined_results$OLS - combined_results$CV
)

cutoff_label <- format(-membership_tolerance, trim = TRUE)
if (print_environment_details) {
  cat(sprintf("\nSELECTED MEMBERSHIP TOLERANCE = %g\n", membership_tolerance))
  cat("min_diff = lambda_min(M_gamma - M_e). below = [max_Me < min_Mgamma].\n")
  cat(sprintf("in_tol0 uses min_diff >= 0. in_selected uses min_diff >= %s.\n",
              cutoff_label))
  for (fit in experiment_results) {
    cat(sprintf("\nn1 = %d, n2 = %d, gamma_CV = %g, min_Mgamma = %.8g\n",
                fit$sample_size_e, fit$sample_size_o, fit$gamma_cv, min(fit$eigenvalues_Mgamma)))
    details <- data.frame(
      environment = fit$data$environment,
      max_Me = fit$data$lambda_max_Me,
      min_diff = fit$data$minimum_eigenvalue_Cgamma,
      below = fit$data$max_Me_below_min_Mgamma,
      in_tol0 = fit$data$in_Cgamma_zero,
      in_selected = fit$data$in_Cgamma
    )
    print(details, row.names = FALSE, max = nrow(details) * ncol(details))
  }
}

# Positive definiteness and membership counts ----
eigenvalue_summary <- do.call(rbind, lapply(experiment_results, function(fit) {
  tests <- fit$data
  data.frame(
    n1 = fit$sample_size_e, n2 = fit$sample_size_o, gamma_cv = fit$gamma_cv,
    Mplus_positive_definite = min(fit$eigenvalues_Mplus) > 0,
    min_Mplus = min(fit$eigenvalues_Mplus), max_Mplus = max(fit$eigenvalues_Mplus),
    min_Mgamma = min(fit$eigenvalues_Mgamma), max_Mgamma = max(fit$eigenvalues_Mgamma),
    smallest_max_Me = min(tests$lambda_max_Me), largest_max_Me = max(tests$lambda_max_Me),
    smallest_min_diff = min(tests$minimum_eigenvalue_Cgamma),
    largest_min_diff = max(tests$minimum_eigenvalue_Cgamma),
    test_environments = nrow(tests),
    max_Me_below_min_Mgamma = sum(tests$max_Me_below_min_Mgamma),
    in_Cgamma_tol_0 = sum(tests$in_Cgamma_zero),
    in_Cgamma_tol_selected = sum(tests$in_Cgamma)
  )
}))
row.names(eigenvalue_summary) <- NULL
# One row per training sample. View(environment_eigenvalues) shows the individual tests.
membership_summary <- with(eigenvalue_summary, data.frame(
  n1, n2, gamma_cv,
  tested = test_environments,
  below = max_Me_below_min_Mgamma,
  in_tol0 = in_Cgamma_tol_0, out_tol0 = test_environments - in_Cgamma_tol_0,
  in_tol = in_Cgamma_tol_selected, out_tol = test_environments - in_Cgamma_tol_selected
))
membership_overview <- data.frame(
  criterion = c("exact", "selected"),
  tolerance = c(0, membership_tolerance),
  training_samples = nrow(eigenvalue_summary),
  samples_with_any_inside = c(sum(eigenvalue_summary$in_Cgamma_tol_0 > 0),
                              sum(eigenvalue_summary$in_Cgamma_tol_selected > 0)),
  distinct_test_environments = length(unique(environment_eigenvalues$environment)),
  environments_ever_inside = c(
    length(unique(environment_eigenvalues$environment[environment_eigenvalues$in_Cgamma_zero])),
    length(unique(environment_eigenvalues$environment[environment_eigenvalues$in_Cgamma_selected]))
  )
)

# Figure 7 and the n = 100 MSE comparison ----
n100 <- experiment_results[["100"]]
dir.create(rna_output_directory, recursive = TRUE, showWarnings = FALSE)
write_mse_difference_histogram(
  n100, file.path(rna_output_directory, "rpe_OLS_minus_CR_MSE_histogram_n100_alternative_n2.pdf")
)

test <- n100$data
difference <- test$OLS - test$CV
paper_summary <- do.call(rbind, lapply(c("all", "inside", "outside"), function(group) {
  rows <- switch(group, all = rep(TRUE, nrow(test)), inside = test$in_Cgamma,
                 outside = !test$in_Cgamma)
  gain <- difference[rows]
  # Rates, means and the maximizing environment are undefined for an empty group.
  group_mean <- function(x) if (length(x)) mean(x) else NA_real_
  best <- if (length(gain)) which.max(gain) else NA_integer_
  data.frame(group = group, gamma_cv = n100$gamma_cv,
             tolerance = unique(test$membership_tolerance), environments = sum(rows),
             lower_MSE_CR = sum(gain > 0), fraction_lower = group_mean(gain > 0),
             mean_OLS = group_mean(test$OLS[rows]), mean_CR = group_mean(test$CV[rows]),
             reduction_percent = 100 * group_mean(gain) / group_mean(test$OLS[rows]),
             largest_reduction = gain[best], environment = test$environment[rows][best])
}))

all_tests <- paper_summary[paper_summary$group == "all", ]

# Console summary. Full-precision diagnostics remain in the tables above.
console_summary <- with(membership_summary, data.frame(
  n1, n2, gammaCV = gamma_cv,
  below, tested,
  exact = paste(in_tol0, out_tol0, sep = "/"),
  selected = paste(in_tol, out_tol, sep = "/")
))

sample_columns <- c("n1", "n2", "gammaCV")

cat("\nTraining eigenvalues of M_plus and M_gamma (gamma = gamma_cv)\n")
cat("Values are ordered from smallest to largest for each sample.\n")
print(training_eigenvalues, row.names = FALSE,
      max = nrow(training_eigenvalues) * ncol(training_eigenvalues))

cat("\nlambda_max(M_e) < lambda_min(M_gamma)\n")
cat("Sufficient condition for membership in Cgamma.\n")
eigenvalue_check <- console_summary[sample_columns]
eigenvalue_check[["Satisfy inequality"]] <- console_summary$below
eigenvalue_check[["Environments tested"]] <- console_summary$tested
print(eigenvalue_check, row.names = FALSE)

cat("\nlambda_min(M_gamma - M_e) >= 0\n")
cat("Exact membership in Cgamma uses this inequality.\n")
cat(sprintf("Inside/outside counts. Selected tolerance = %g.\n", membership_tolerance))
membership_check <- console_summary[sample_columns]
membership_check[["in/out (>= 0)"]] <- console_summary$exact
if (membership_tolerance > 0) {
  membership_check[[paste0("in/out (>= ", cutoff_label, ")")]] <- console_summary$selected
}
print(membership_check, row.names = FALSE)

cat(sprintf("\nM_plus positive definite in %d/%d training samples.\n",
            sum(eigenvalue_summary$Mplus_positive_definite), nrow(eigenvalue_summary)))
cat(sprintf("\nWe used %d training samples (the full sample and %d subsamples).\n",
            nrow(membership_summary), length(sample_sizes)))
cat("At tolerance 0, Cgamma contains at least one test environment\n")
cat(sprintf("for %d of the %d training samples.\n",
            membership_overview$samples_with_any_inside[1], nrow(membership_summary)))
sample_labels <- c("full sample", paste("n =", sample_sizes))
samples_inside_at_zero <- sample_labels[membership_summary$in_tol0 > 0]
if (length(samples_inside_at_zero) > 0) {
  writeLines(strwrap(paste(samples_inside_at_zero, collapse = ", "), width = 60, indent = 2))
}
if (membership_tolerance > 0) {
  cat(sprintf("At tolerance %g, Cgamma contains at least one test environment\n",
              membership_tolerance))
  cat(sprintf("for %d of the %d training samples.\n",
              membership_overview$samples_with_any_inside[2], nrow(membership_summary)))
}

# Compare test MSE at each training size. Each test environment counts once.
mse_by_sample <- do.call(rbind, lapply(experiment_results, function(fit) {
  gain <- fit$data$OLS - fit$data$CV
  data.frame(
    n1 = fit$sample_size_e, n2 = fit$sample_size_o, gammaCV = fit$gamma_cv,
    CR_wins = sum(gain > 0), OLS_wins = sum(gain < 0), equal = sum(gain == 0),
    pct_CR_wins = 100 * mean(gain > 0)
  )
}))

cat("\nCR versus OLS on all test environments\n")
cat("In each environment the method with the lower test MSE wins.\n")
mse_comparison <- with(mse_by_sample, data.frame(
  n1, n2, gammaCV,
  "CR wins" = CR_wins, "OLS wins" = OLS_wins, "Ties" = equal,
  "CR win %" = round(pct_CR_wins, 1),
  check.names = FALSE
))
print(mse_comparison, row.names = FALSE)

# Eigenvalue tables in the RStudio Data Viewer ----
if (interactive() && Sys.getenv("RSTUDIO") == "1") {
  View(eigenvalue_summary)
  View(environment_eigenvalues)
  View(training_eigenvalues)
}

# Optional inspection of training and test moments ----

# names(experiment_results)
# fit <- experiment_results[["full"]]  # Use "100" for 100 cells per training group.
# print(fit$M_plus)
# print(fit$M_gamma)
#
# names(fit$M_e)  # List the test environments for this fit.
# M_e <- fit$M_e[["ENSG00000241837"]]  # Choose a test environment.
# print(M_e)
# print(fit$M_gamma - M_e)
#
# Other training matrices used to construct M_gamma:
# print(fit$M_1)
# print(fit$M_2)
# print(fit$M_0)
# print(fit$M_delta_plus)
