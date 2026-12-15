# Section 3.3.2, Figure 5. Heteroskedastic structural causal model (Example 3).

n <- 1000L
beta_true <- c(1, 0)
gamma_grid <- seq(0, 200, by = 0.1)

parameters <- data.frame(
  row.names = c("e1", "e2"),
  a = c(3, 4), b = c(1, 10), kappa = c(1, 4)
)

# If the mean rounds to 0 or 1, use the limiting point mass.
draw_beta <- function(mu, kappa) {
  z <- mu
  inside <- mu > 0 & mu < 1
  z[inside] <- rbeta(sum(inside), kappa * mu[inside], kappa * (1 - mu[inside]))
  z
}

simulate_environment <- function(n, params) {
  x1 <- rbeta(n, params$a, params$b)
  y  <- draw_beta(x1, 1)
  x2 <- draw_beta(y^2, params$kappa)
  z <- cbind(X1 = x1, X2 = x2, Y = y)
  z[z == 0] <- .Machine$double.xmin
  z[z == 1] <- 1 - .Machine$double.eps / 2
  z
}

simulate_environment_1 <- function(n) {
  simulate_environment(n, parameters["e1", ])
}
simulate_environment_2 <- function(n) {
  simulate_environment(n, parameters["e2", ])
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

source("code/functions/datautil.R", local = TRUE)
source("code/functions/measurements.R", local = TRUE)
source("code/functions/cd.R", local = TRUE)
source("code/functions/ols.R", local = TRUE)
source("code/functions/cross_valid_fun_n.R", local = TRUE)
source("code/functions/confidence_intervals.R", local = TRUE)
source("code/functions/visualizations.R", local = TRUE)

# Constraint (9) and population risk (10) at beta_CP ----
population_cp <- with(parameters, {
  s <- a + b
  stopifnot(isTRUE(all.equal(
    4 * a * b * (2 * a + b + 3), s * (s + 1) * (s + 2)
  )))
  a * b / (2 * s * (s + 1))
})
stopifnot(isTRUE(all.equal(
  population_cp, with(parameters, (a + b + 2) / (8 * (2 * a + b + 3)))
)))

empirical_risks <- function(beta) {
  c(e1 = risk(data$Xe, data$ye, beta), e2 = risk(data$Xo, data$yo, beta))
}
risks_cp <- data.frame(
  parameters, population = population_cp, empirical = empirical_risks(beta_true)
)

risk_delta_cp <- c(
  population = risks_cp["e1", "population"] - risks_cp["e2", "population"],
  empirical = risks_cp["e1", "empirical"] - risks_cp["e2", "empirical"]
)

# Cross-validation of the convexified risk difference ----
estimators <- setNames(lapply(gamma_grid, make_estimator), gamma_grid)
set.seed(456L)
cv <- cross_validation(5L, data, estimators)
gamma_index <- which.min(cv$mean_abs_rdelta)
gamma_cv <- as.numeric(cv$best_gamma)

matrices <- build_matrices(data)
beta_rl <- drop(compute_cd(matrices))
beta_ols <- drop(compute_ols(matrices))
beta_path <- estimate_beta_path_ci(data, gamma_grid)
beta_gamma_cv <- beta_path[, gamma_index]

empirical_risk_path <- data.frame(
  gamma = gamma_grid, t(apply(beta_path, 2L, empirical_risks)), row.names = NULL
)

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

# Figure 5b and 5c. The log scale omits gamma = 0. ----
output_directory <- "output/simulations"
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

estimates <- data.frame(
  coefficient = c("X1", "X2"), OLS = beta_ols, CR = beta_gamma_cv,
  RL = beta_rl, CP = beta_true, gamma_cv = gamma_cv
)
fit <- list(
  path = beta_path, gamma_grid = gamma_grid, beta_rl = beta_rl,
  gamma_cv = gamma_cv, intervals = bands, cv = cv, estimates = estimates,
  risks_cp = risks_cp, risk_delta_cp = risk_delta_cp,
  empirical_risk_path = empirical_risk_path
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
cat("Risks at beta_CP = (1, 0) by environment (Example 3)\n")
print(risks_cp, digits = 8)
cat("Signed risk difference at beta_CP (e1 minus e2)\n")
print(risk_delta_cp, digits = 8)
cat("In-sample MSE at the selected gamma (full-sample fit)\n")
print(empirical_risk_path[gamma_index, ], row.names = FALSE, digits = 8)
