# Section 4.2, Figure 8(b). Save the Causal Chamber results to output/figure_08_b.csv.
paper_root <- local({
  # Rscript supplies --file. When source() is nested, use the innermost source file.
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script <- if (length(file_arg)) sub("^--file=", "", file_arg[1L]) else "code/run_chamber.R"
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

source(file.path(paper_root, "code/functions/datautil.R"), local = TRUE)
source(file.path(paper_root, "code/functions/cross_valid_fun_n.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_preprocessing.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_estimation.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_cross_validation.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_hotelling_t_squared_tests.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_pair_tests.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_screening.R"), local = TRUE)
source(file.path(paper_root, "code/functions/chamber_results.R"), local = TRUE)

# Paper specification: quadratic splines with one knot at zero and 5% Hotelling tests.
fixed_knots <- 0
significance_level <- 0.05
pseudoinverse_tolerance <- 1e-8
target <- "ir_2"

predictors <- c(
  "red", "green", "blue", "current", "pol_1", "pol_2",
  "ir_1", "vis_1", "vis_2", "ir_3", "vis_3",
  "l_11", "l_12", "l_21", "l_22", "l_31", "l_32"
)
direct_causes <- c("red", "green", "blue", "l_21", "l_22")
non_causes <- setdiff(predictors, direct_causes)
required_columns <- c(predictors, target)
gamma_grid <- seq(0, 3, by = 0.01)
terms_per_predictor <- 2L + length(fixed_knots)
fold_count <- 5L

use_exact_cv <- tolower(Sys.getenv(
  "CHAMBER_PAIR_EXACT_CV", "false"
)) %in% c("true", "1", "yes")
fit_basis_cross_validation <- if (use_exact_cv) {
  fit_basis_cross_validation_exact
} else {
  fit_basis_cross_validation_hybrid
}

environment_data <- read_chamber_environments(
  file.path(paper_root, "data/lt_interventions_standard_v1"), required_columns,
  exclude_ir2_related_environments = TRUE
)
environment_files <- names(environment_data)
pair_indices <- select_chamber_pairs(environment_files)
screening_results <- screen_chamber_pairs(pair_indices)
best_fit <- best_chamber_pair(screening_results, environment_files)
classification_recap <- build_classification_recap(screening_results, fixed_knots)
positive_gamma_results <- classification_recap$positive_gamma_results
positive_gamma_metrics <- classification_recap$positive_gamma_metrics
gamma_zero_results <- classification_recap$gamma_zero_results
gamma_zero_metrics <- classification_recap$gamma_zero_metrics
print_classification_recap(classification_recap)

cat("SUCCESSFUL_PAIRS=", classification_recap$successful_pairs, "\n", sep = "")
cat("DESIRED_PAIRS=", classification_recap$desired_pairs, "\n", sep = "")
cat("DESIRED_ALL_DIRECT_PAIRS=", classification_recap$desired_all_direct_pairs, "\n", sep = "")

average_direct_causes <- c(
  OLS = mean(positive_gamma_results$OLS_direct_rejected),
  CR = mean(positive_gamma_results$CV_direct_rejected)
)
cat("\nAverage number of direct causes identified (gamma_CV > 0):\n")
print(average_direct_causes)

figure_8b_data <- write_chamber_figure_8b_data(
  screening_results, classification_recap, file.path(paper_root, "output/figure_08_b.csv")
)
