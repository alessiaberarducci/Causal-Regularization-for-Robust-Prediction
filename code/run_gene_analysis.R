# Source this file to print the RPE1 results and save Figure 8 in output/rna/.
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
print_environment_details <- TRUE  # Print every test environment for each training sample.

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
  cat(sprintf("in_zero uses min_diff >= 0. in_selected uses min_diff >= %s.\n",
              cutoff_label))
  for (fit in experiment_results) {
    cat(sprintf("\nn1 = %d, n2 = %d, gamma_CV = %g, min_Mgamma = %.8g\n",
                fit$sample_size_e, fit$sample_size_o, fit$gamma_cv, min(fit$eigenvalues_Mgamma)))
    details <- data.frame(
      environment = fit$data$environment,
      max_Me = fit$data$lambda_max_Me,
      min_diff = fit$data$minimum_eigenvalue_Cgamma,
      below = fit$data$max_Me_below_min_Mgamma,
      in_zero = fit$data$in_Cgamma_zero,
      in_selected = fit$data$in_Cgamma
    )
    print(details, row.names = FALSE, max = nrow(details) * ncol(details))
  }
}

cat(sprintf("Full training sample: n1 = %d, n2 = %d\n", nrow(full_training$Xe), nrow(full_training$Xo)))
cat(sprintf("SELECTED TOLERANCE = %g. Inside Cgamma if the minimum eigenvalue is >= %s.\n",
            membership_tolerance, cutoff_label))
print(summary_table, row.names = FALSE)
cat("Worst-risk comparison at each gamma_CV:\n")
print(
  combined_worst_risks[, c(
    "sample_label", "gamma_cv", "method",
    "Rdelta_plus", "Rplus", "worst_risk_Rgamma"
  )],
  row.names = FALSE
)

cat("\nTraining eigenvalues, from smallest to largest within each fit:\n")
print(training_eigenvalues, row.names = FALSE, max = nrow(training_eigenvalues) * ncol(training_eigenvalues))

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
    inside_zero = sum(tests$in_Cgamma_zero),
    inside_selected = sum(tests$in_Cgamma)
  )
}))
row.names(eigenvalue_summary) <- NULL
cat(sprintf("\nEigenvalue summary. Selected tolerance = %g; exact tolerance = 0.\n",
            membership_tolerance))
print(eigenvalue_summary, row.names = FALSE)
cat("The strict comparison max_Me < min_Mgamma is sufficient for membership.\n")

membership_overview <- data.frame(
  criterion = c("exact", "selected"),
  tolerance = c(0, membership_tolerance),
  training_samples = nrow(eigenvalue_summary),
  samples_with_any_inside = c(sum(eigenvalue_summary$inside_zero > 0),
                              sum(eigenvalue_summary$inside_selected > 0)),
  distinct_test_environments = length(unique(environment_eigenvalues$environment)),
  environments_ever_inside = c(
    length(unique(environment_eigenvalues$environment[environment_eigenvalues$in_Cgamma_zero])),
    length(unique(environment_eigenvalues$environment[environment_eigenvalues$in_Cgamma_selected]))
  )
)
print(membership_overview, row.names = FALSE)

# Figure 8 and the n = 100 MSE comparison ----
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
nonempty_groups <- paper_summary$environments > 0L
print(paper_summary[nonempty_groups, ], row.names = FALSE)
for (group in paper_summary$group[!nonempty_groups]) {
  cat(sprintf("%s: 0 test environments at tolerance %g. MSE statistics are undefined.\n",
              group, membership_tolerance))
}
