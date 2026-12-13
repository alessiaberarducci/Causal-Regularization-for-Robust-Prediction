# Section 3.3.2, Figure 5. Heteroskedastic structural causal model (Example 3).
# X1 -> Y -> X2. Both environments share the same law of Y given X1.

# Data in the two environments ----
n <- 1000L   # observations in each environment
beta_true <- c(1, 0)
gamma_grid <- seq(0, 200, by = 0.1)

# The shapes are kappa * mu and kappa * (1 - mu).
# Very small Beta shapes can round a draw to exactly 0 or 1 in double precision.
# Use the limiting point mass at those means so rbeta only sees positive shapes.
draw_beta <- function(mu, kappa) {
  z <- mu
  inside <- mu > 0 & mu < 1
  z[inside] <- rbeta(sum(inside), kappa * mu[inside], kappa * (1 - mu[inside]))
  z
}

simulate_environment <- function(n, a, b, kappa) {
  x1 <- rbeta(n, a, b)
  y  <- draw_beta(x1, 1)
  x2 <- draw_beta(y^2, kappa)
  z <- cbind(X1 = x1, X2 = x2, Y = y)
  # Move only rounded endpoints into (0,1) after generating the full chain.
  z[z == 0] <- .Machine$double.xmin
  z[z == 1] <- 1 - .Machine$double.eps / 2
  z
}

simulate_environment_1 <- function(n) {
  simulate_environment(n, a = 3, b = 1, kappa = 1)
}
simulate_environment_2 <- function(n) {
  simulate_environment(n, a = 4, b = 10, kappa = 4)
}

as_two_environments <- function(e1, e2) {
  list(
    Xe = e1[, c("X1", "X2"), drop = FALSE], ye = e1[, "Y"],
    Xo = e2[, c("X1", "X2"), drop = FALSE], yo = e2[, "Y"]
  )
}

set.seed(123L)
e1 <- simulate_environment_1(n)
e2 <- simulate_environment_2(n)
data <- as_two_environments(e1, e2)

# Load the estimation and plotting functions ----
# Source and Rscript can start in a different working directory.
cli_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
entry_file <- dynGet("ofile", ifnotfound = cli_file)
paths <- c(entry_file, gsub("~+~", " ", entry_file, fixed = TRUE), basename(entry_file),
           "example_3_3_2.R", "code/simulations/example_3_3_2.R")
example_file <- paths[basename(paths) == "example_3_3_2.R" & file.exists(paths)][1L]
project_dir <- normalizePath(file.path(dirname(example_file), "../.."), mustWork = TRUE)
functions_dir <- file.path(project_dir, "code", "functions")
source(file.path(functions_dir, "datautil.R"), local = TRUE)
source(file.path(functions_dir, "cd.R"), local = TRUE)
source(file.path(functions_dir, "ols.R"), local = TRUE)
source(file.path(functions_dir, "cross_valid_fun_n.R"), local = TRUE)
source(file.path(functions_dir, "confidence_intervals.R"), local = TRUE)
source(file.path(functions_dir, "visualizations.R"), local = TRUE)

# Select gamma by five-fold cross-validation ----
# Minimize the average held-out convexified risk difference over all five folds.
# The grid includes pooled OLS at gamma = 0.
estimators <- setNames(lapply(gamma_grid, make_estimator), gamma_grid)
set.seed(456L)
cv <- cross_validation(5L, data, estimators)
gamma_index <- which.min(cv$mean_abs_rdelta)
gamma_cv <- as.numeric(cv$best_gamma)

# Refit on the full sample, with no intercept or centering ----
matrices <- build_matrices(data)
beta_rl <- drop(compute_cd(matrices))
beta_ols <- drop(compute_ols(matrices))
beta_path <- estimate_beta_path_ci(data, gamma_grid)
beta_gamma_cv <- beta_path[, gamma_index]

# Pointwise 95% Monte Carlo bands ----
simulate_for_bands <- function(n) {
  e1 <- simulate_environment_1(n)
  e2 <- simulate_environment_2(n)
  as_two_environments(e1, e2)
}

ci_repetitions <- as.integer(Sys.getenv("PAPER_EXAMPLE_CI_REPS", "500"))
if (is.na(ci_repetitions) || ci_repetitions < 2L) {
  stop("PAPER_EXAMPLE_CI_REPS must be an integer of at least two.")
}
bands <- beta_path_confidence_intervals(
  simulate_for_bands, n, gamma_grid,
  repetitions = ci_repetitions, level = 0.95, seed = 2028L
)

# Figure 5b and 5c. The log axes omit only the zero candidate from the plots. ----
output_directory <- file.path(project_dir, "output", "simulations")
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
plot_beta_path(
  beta_path, gamma_grid, beta_rl, gamma_cv,
  beta_true = beta_true, file = file.path(output_directory, "figure_05_b.pdf"),
  x_max = max(gamma_grid), log_x = TRUE,
  beta_lower = bands$beta_lower, beta_upper = bands$beta_upper,
  reference_label = "star", truth_label = "CP", function_notation = TRUE,
  legend_y_offset = 0.31, bottom_margin = 8.8, pdf_family = "serif"
)
plot_cv_risk(
  cv, gamma_grid, file = file.path(output_directory, "figure_05_c.pdf"),
  x_max = max(gamma_grid), log_x = TRUE
)

# Coefficients at the selected gamma ----
estimates <- data.frame(
  coefficient = c("X1", "X2"), OLS = beta_ols, CR = beta_gamma_cv,
  RL = beta_rl, CP = beta_true, gamma_cv = gamma_cv
)
fit <- list(
  path = beta_path, gamma_grid = gamma_grid, beta_rl = beta_rl,
  gamma_cv = gamma_cv, intervals = bands, cv = cv, estimates = estimates
)
stopifnot(
  all(e1 > 0 & e1 < 1), all(e2 > 0 & e2 < 1),
  all(is.finite(beta_path)), all(is.finite(cv$foldwise_rdelta)),
  gamma_index == which.min(colMeans(cv$foldwise_rdelta)),
  abs(gamma_cv - gamma_grid[gamma_index]) < 1e-10,
  max(abs(beta_path[, 1L] - beta_ols)) < 1e-10,
  all(bands$beta_lower <= bands$beta_upper)
)
cat("Section 3.3.2   Figure 5   gamma_CV =", gamma_cv, "\n")
print(estimates, row.names = FALSE)
