# Section 2.6.2, Figure 3. Different response mechanisms in the two environments.

# Data in the two environments ----
n <- 100L  # Observations per environment

# Environment e1: X1 determines Y, then Y determines X2.
simulate_environment_1 <- function(n) {
  x1 <- rexp(n, rate = 1)
  y <- rpois(n, lambda = x1)
  x2 <- -y + runif(n, min = -0.5, max = 0.5)
  data.frame(X1 = x1, X2 = x2, Y = y)
}

# Environment e2: X1 and X2 are independent. Both enter the response.
simulate_environment_2 <- function(n) {
  x1 <- rpois(n, lambda = 1)
  x2 <- rexp(n, rate = 1)
  y <- log1p(x1 + x2) + rnorm(n, mean = 0, sd = 1)
  data.frame(X1 = x1, X2 = x2, Y = y)
}

set.seed(134L)
e1 <- simulate_environment_1(n)
e2 <- simulate_environment_2(n)
data <- list(
  Xe = as.matrix(e2[, c("X1", "X2"), drop = FALSE]),
  ye = e2$Y,
  Xo = as.matrix(e1[, c("X1", "X2"), drop = FALSE]),
  yo = e1$Y
)

# Load the estimation and plotting functions ----
# Source and Rscript can start in a different working directory.
cli_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
entry_file <- dynGet("ofile", ifnotfound = cli_file)
paths <- c(entry_file, gsub("~+~", " ", entry_file, fixed = TRUE), basename(entry_file),
           "example_2_6_2.R", "code/simulations/example_2_6_2.R")
example_file <- paths[basename(paths) == "example_2_6_2.R" & file.exists(paths)][1L]
project_dir <- normalizePath(file.path(dirname(example_file), "../.."), mustWork = TRUE)
functions_dir <- file.path(project_dir, "code", "functions")
source(file.path(functions_dir, "datautil.R"), local = TRUE)
source(file.path(functions_dir, "cd.R"), local = TRUE)
source(file.path(functions_dir, "ols.R"), local = TRUE)
source(file.path(functions_dir, "cross_valid_fun_n.R"), local = TRUE)
source(file.path(functions_dir, "confidence_intervals.R"), local = TRUE)
source(file.path(functions_dir, "visualizations.R"), local = TRUE)

# Select gamma by five-fold cross-validation ----
gamma_grid <- seq(0, 300, by = 0.1)
estimators <- setNames(lapply(gamma_grid, make_estimator), gamma_grid)
cv <- cross_validation(5L, data, estimators)
gamma_index <- which.min(cv$mean_abs_rdelta)
gamma_cv <- as.numeric(cv$best_gamma)

# Refit on the full sample ----
matrices <- build_matrices(data)
beta_rl <- drop(compute_cd(matrices))
beta_ols <- drop(compute_ols(matrices))
beta_path <- estimate_beta_path_ci(data, gamma_grid)
beta_gamma_cv <- beta_path[, gamma_index]

# Pointwise 95% Monte Carlo bands ----
simulate_for_bands <- function(n) {
  e1 <- simulate_environment_1(n)
  e2 <- simulate_environment_2(n)
  list(
    Xe = as.matrix(e2[, c("X1", "X2"), drop = FALSE]),
    ye = e2$Y,
    Xo = as.matrix(e1[, c("X1", "X2"), drop = FALSE]),
    yo = e1$Y
  )
}

ci_repetitions <- as.integer(Sys.getenv("PAPER_EXAMPLE_CI_REPS", "500"))
if (is.na(ci_repetitions) || ci_repetitions < 2L) {
  stop("PAPER_EXAMPLE_CI_REPS must be an integer of at least two.")
}
bands <- beta_path_confidence_intervals(
  simulate_for_bands, n, gamma_grid,
  repetitions = ci_repetitions, level = 0.95, seed = 2027L
)

# Figure 3b: coefficient paths. Figure 3c: cross-validation risk. ----
output_directory <- file.path(project_dir, "output", "simulations")
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

plot_beta_path(
  beta_path, gamma_grid, beta_rl, gamma_cv,
  beta_true = NULL,
  file = file.path(output_directory, "figure_03_b.pdf"),
  x_max = 50,
  beta_lower = bands$beta_lower, beta_upper = bands$beta_upper,
  reference_label = "RL", truth_label = "CP"
)
plot_cv_risk(
  cv, gamma_grid,
  file = file.path(output_directory, "figure_03_c.pdf"),
  x_max = 15
)

# Coefficients at the selected gamma ----
estimates <- data.frame(
  coefficient = c("X1", "X2"),
  OLS = beta_ols,
  CR = beta_gamma_cv,
  RL = beta_rl,
  gamma_cv = gamma_cv
)
fit <- list(
  path = beta_path, gamma_grid = gamma_grid, beta_rl = beta_rl,
  gamma_cv = gamma_cv, intervals = bands, cv = cv, estimates = estimates
)
cat("Section 2.6.2   Figure 3   gamma_CV =", gamma_cv, "\n")
print(estimates, row.names = FALSE)
