# Section 3.2.2, Figure 5. Non-aligned intervention shifts.

# Data in the two environments ----
n <- 1000L  # Observations per environment

mean_A1 <- 3
mean_A2 <- 1

# Coordinate order in B: X1, X2, Y.
B <- matrix(
  c(
    0, 0, 0,
    0, 0, -1,
    1, 0, 0
  ),
  nrow = 3, byrow = TRUE
)
M <- solve(diag(3) - B)

# Environment e1 has an additive shift only on X1.
simulate_environment_1 <- function(n) {
  epsilon_e1 <- matrix(rnorm(n * 3), ncol = 3)
  A_e1 <- cbind(
    A_1 = rnorm(n, mean = mean_A1, sd = 1),
    A_2 = rep(0, n),
    A_Y = rep(0, n)
  )
  Z_e1 <- t(M %*% t(epsilon_e1 + A_e1))
  colnames(Z_e1) <- c("X1", "X2", "Y")
  Z_e1
}

# Environment e2 has an additive shift only on X2.
simulate_environment_2 <- function(n) {
  epsilon_e2 <- matrix(rnorm(n * 3), ncol = 3)
  A_e2 <- cbind(
    A_1 = rep(0, n),
    A_2 = rnorm(n, mean = mean_A2, sd = 1),
    A_Y = rep(0, n)
  )
  Z_e2 <- t(M %*% t(epsilon_e2 + A_e2))
  colnames(Z_e2) <- c("X1", "X2", "Y")
  Z_e2
}

set.seed(123L)
e1 <- simulate_environment_1(n)
e2 <- simulate_environment_2(n)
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
           "example_3_2_2.R", "code/simulations/example_3_2_2.R")
example_file <- paths[basename(paths) == "example_3_2_2.R" & file.exists(paths)][1L]
project_dir <- normalizePath(file.path(dirname(example_file), "../.."), mustWork = TRUE)
functions_dir <- file.path(project_dir, "code", "functions")
source(file.path(functions_dir, "datautil.R"), local = TRUE)
source(file.path(functions_dir, "cd.R"), local = TRUE)
source(file.path(functions_dir, "ols.R"), local = TRUE)
source(file.path(functions_dir, "cross_valid_fun_n.R"), local = TRUE)
source(file.path(functions_dir, "confidence_intervals.R"), local = TRUE)
source(file.path(functions_dir, "visualizations.R"), local = TRUE)

# Select gamma by five-fold cross-validation ----
gamma_grid <- seq(0, 30, by = 0.1)
estimators <- setNames(lapply(gamma_grid, make_estimator), gamma_grid)
set.seed(456L)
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
    Xe = e1[, c("X1", "X2"), drop = FALSE],
    ye = e1[, "Y"],
    Xo = e2[, c("X1", "X2"), drop = FALSE],
    yo = e2[, "Y"]
  )
}

ci_repetitions <- as.integer(Sys.getenv("PAPER_EXAMPLE_CI_REPS", "500"))
if (is.na(ci_repetitions) || ci_repetitions < 2L) {
  stop("PAPER_EXAMPLE_CI_REPS must be an integer of at least two.")
}
bands <- beta_path_confidence_intervals(
  simulate_for_bands, n, gamma_grid,
  repetitions = ci_repetitions, level = 0.95, seed = 2028L
)

# Figure 5b: coefficient paths. Figure 5c: cross-validation risk. ----
output_directory <- file.path(project_dir, "output", "simulations")
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

plot_beta_path(
  beta_path, gamma_grid, beta_rl, gamma_cv,
  beta_true = c(1, 0),
  file = file.path(output_directory, "figure_05_b.pdf"),
  x_max = 30,
  beta_lower = bands$beta_lower, beta_upper = bands$beta_upper,
  reference_label = "RL", truth_label = "CP"
)
plot_cv_risk(
  cv, gamma_grid,
  file = file.path(output_directory, "figure_05_c.pdf"),
  x_max = 30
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
cat("Section 3.2.2   Figure 5   gamma_CV =", gamma_cv, "\n")
print(estimates, row.names = FALSE)
