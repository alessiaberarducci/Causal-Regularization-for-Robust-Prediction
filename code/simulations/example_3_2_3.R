# Section 3.2.3, Figure 6. Heteroskedastic noise in the response.

# Data in the two environments ----
n <- 1000L  # Observations per environment

# Environment e1: only X1 receives a shift.
simulate_environment_1 <- function(n, shift_x1) {
  x1 <- rnorm(n) + shift_x1
  y <- x1 + sqrt(1 + (x1 - 1)^2) * rnorm(n)
  x2 <- y + rnorm(n)
  cbind(X1 = x1, X2 = x2, Y = y)
}

# Environment e2: only X2 receives a shift.
simulate_environment_2 <- function(n, shift_x2) {
  x1 <- rnorm(n)
  y <- x1 + sqrt(1 + (x1 - 1)^2) * rnorm(n)
  x2 <- y + rnorm(n) + shift_x2
  cbind(X1 = x1, X2 = x2, Y = y)
}

set.seed(123L)
shift_x1 <- rnorm(n, mean = 1, sd = 1)
shift_x2 <- rnorm(n, mean = 1, sd = 1)
e1 <- simulate_environment_1(n, shift_x1)
e2 <- simulate_environment_2(n, shift_x2)
data <- list(
  Xe = e1[, c("X1", "X2"), drop = FALSE],
  ye = e1[, "Y"],
  Xo = e2[, c("X1", "X2"), drop = FALSE],
  yo = e2[, "Y"]
)

# Load the estimation and plotting functions ----
# Source and Rscript can start in a different working directory.
cli_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
entry_file <- dynGet("ofile", ifnotfound = cli_file)
paths <- c(entry_file, gsub("~+~", " ", entry_file, fixed = TRUE), basename(entry_file),
           "example_3_2_3.R", "code/simulations/example_3_2_3.R")
example_file <- paths[basename(paths) == "example_3_2_3.R" & file.exists(paths)][1L]
project_dir <- normalizePath(file.path(dirname(example_file), "../.."), mustWork = TRUE)
functions_dir <- file.path(project_dir, "code", "functions")
source(file.path(functions_dir, "datautil.R"), local = TRUE)
source(file.path(functions_dir, "cd.R"), local = TRUE)
source(file.path(functions_dir, "cross_valid_fun_n.R"), local = TRUE)
source(file.path(functions_dir, "confidence_intervals.R"), local = TRUE)
source(file.path(functions_dir, "visualizations.R"), local = TRUE)

# Select gamma by five-fold cross-validation ----
cv_grid <- seq(0, 30, by = 0.1)
path_grid <- seq(0, 50, by = 0.1)
estimators <- setNames(lapply(cv_grid, make_estimator), cv_grid)
set.seed(456L)
sample_data <- data
cv <- cross_validation(5L, sample_data, estimators)
selected <- which.min(cv$mean_abs_rdelta)
gamma_cv <- cv_grid[selected]

# Refit on the full sample ----
matrices <- build_matrices(data)
reference <- drop(compute_cd(matrices))
path <- estimate_beta_path_ci(data, path_grid)
beta_ols <- path[, match(0, path_grid)]
beta_gamma_cv <- path[, match(gamma_cv, path_grid)]

# Pointwise 95% Monte Carlo bands ----
simulate_for_bands <- function(n) {
  shift_x1 <- rnorm(n, mean = 1, sd = 1)
  shift_x2 <- rnorm(n, mean = 1, sd = 1)
  e1 <- simulate_environment_1(n, shift_x1)
  e2 <- simulate_environment_2(n, shift_x2)
  list(
    Xe = e1[, c("X1", "X2"), drop = FALSE],
    ye = e1[, "Y"],
    Xo = e2[, c("X1", "X2"), drop = FALSE],
    yo = e2[, "Y"]
  )
}

ci_repetitions <- 500L
bands <- beta_path_confidence_intervals(
  simulate_for_bands, n, path_grid,
  repetitions = ci_repetitions, level = 0.95, seed = 2028L
)

stopifnot(
  isTRUE(all.equal(gamma_cv, as.numeric(cv$best_gamma))),
  selected == which.min(colMeans(cv$foldwise_rdelta)),
  all(is.finite(path)), all(is.finite(cv$foldwise_rdelta)),
  all(bands$beta_lower <= bands$beta_upper)
)

# Figure 6b: coefficient paths. Figure 6c: cross-validation risk. ----
output_directory <- file.path(project_dir, "output", "simulations")
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

plot_beta_path(
  path, path_grid, reference, gamma_cv,
  beta_true = c(1, 0),
  file = file.path(output_directory, "figure_06_b.pdf"),
  x_max = 50,
  beta_lower = bands$beta_lower, beta_upper = bands$beta_upper,
  reference_label = "star", truth_label = "CP",
  legend_align = "center", legend_cex = 1,
  legend_y_offset = 0.31, bottom_margin = 8.8,
  function_notation = TRUE, pdf_family = "serif"
)
plot_cv_risk(
  cv, cv_grid,
  file = file.path(output_directory, "figure_06_c.pdf"),
  x_max = 30, x_ticks = seq(0, max(cv_grid), by = 5),
  show_folds = FALSE, pdf_family = "serif"
)

# Coefficients at the selected gamma ----
estimates <- data.frame(
  coefficient = c("X1", "X2"),
  OLS = beta_ols,
  CR = beta_gamma_cv,
  RL = reference,
  gamma_cv = gamma_cv
)
cat("Section 3.2.3 (Example 3), Figure 6: gamma_CV =", gamma_cv, "\n")
print(estimates, row.names = FALSE)
