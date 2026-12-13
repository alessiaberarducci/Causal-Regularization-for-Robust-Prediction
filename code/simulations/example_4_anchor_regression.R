# Section 3.4 (Example 4), Figure 6b. Causal regularization and anchor regression.

# Figure 6a. Data in the two environments ----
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

set.seed(123L)

# Environment e1 has an additive shift only on X1.
epsilon_e1 <- matrix(rnorm(n * 3), ncol = 3)
A_e1 <- cbind(
  A_1 = rnorm(n, mean = mean_A1, sd = 1),
  A_2 = rep(0, n),
  A_Y = rep(0, n)
)
Z_e1 <- t(M %*% t(epsilon_e1 + A_e1))
colnames(Z_e1) <- c("X1", "X2", "Y")

# Environment e2 has an additive shift only on X2.
epsilon_e2 <- matrix(rnorm(n * 3), ncol = 3)
A_e2 <- cbind(
  A_1 = rep(0, n),
  A_2 = rnorm(n, mean = mean_A2, sd = 1),
  A_Y = rep(0, n)
)
Z_e2 <- t(M %*% t(epsilon_e2 + A_e2))
colnames(Z_e2) <- c("X1", "X2", "Y")

data <- list(
  Xe = Z_e1[, c("X1", "X2")],
  ye = Z_e1[, "Y"],
  Xo = Z_e2[, c("X1", "X2")],
  yo = Z_e2[, "Y"]
)

# Load the estimation and plotting functions ----
# Source and Rscript can start in a different working directory.
cli_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
entry_file <- dynGet("ofile", ifnotfound = cli_file)
paths <- c(entry_file, gsub("~+~", " ", entry_file, fixed = TRUE), basename(entry_file),
           "example_4_anchor_regression.R", "code/simulations/example_4_anchor_regression.R")
example_file <- paths[basename(paths) == "example_4_anchor_regression.R" & file.exists(paths)][1L]
project_dir <- normalizePath(file.path(dirname(example_file), "../.."), mustWork = TRUE)
functions_dir <- file.path(project_dir, "code", "functions")
source(file.path(functions_dir, "datautil.R"), local = TRUE)
source(file.path(functions_dir, "cd.R"), local = TRUE)
source(file.path(functions_dir, "cross_valid_fun_n.R"), local = TRUE)
source(file.path(functions_dir, "confidence_intervals.R"), local = TRUE)
source(file.path(functions_dir, "anchor_infinity.R"), local = TRUE)
source(file.path(functions_dir, "anchor_regression.R"), local = TRUE)
source(file.path(functions_dir, "visualizations.R"), local = TRUE)

# Pool the two samples and center the binary environment indicator ----
X <- rbind(data$Xe, data$Xo)
y <- c(data$ye, data$yo)
environment_indicator <- c(rep(0, nrow(data$Xe)), rep(1, nrow(data$Xo)))
anchor <- matrix(environment_indicator - mean(environment_indicator), ncol = 1L)

# Fit both coefficient paths without an intercept ----
gamma_grid <- seq(0, 30, by = 0.1)
cr <- estimate_beta_path_ci(data, gamma_grid)
# Here Gdelta has full rank, so the limit solves Gdelta %*% beta = Zdelta.
cr_limit <- drop(compute_cd(moments(data)))
ar <- vapply(gamma_grid, function(gamma) {
  fit_anchor_regression(X, y, anchor, gamma)
}, numeric(2L))
ar_limit <- fit_anchor_infinity(X, y, anchor, intercept = FALSE)

# Figure 6b. Plot the coefficient paths and their limits ----
output_directory <- file.path(project_dir, "output", "simulations")
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
draw_paper_plot(file.path(output_directory, "figure_06.pdf"), 7, 5, draw = function(screen) {
  par(family = if (screen) "" else "serif", mar = c(8.0, 5.2, 1.2, 2.6), mgp = c(2.7, 0.8, 0),
      cex.axis = 1.1, cex.lab = 1.1, lend = "round")
  matplot(gamma_grid, t(cr), type = "l", lty = 1, lwd = 2,
          col = "black", xlab = expression(gamma), ylab = expression(beta[gamma]),
          ylim = range(cr, ar, ar_limit$coefficients, c(1, 0)) + c(-0.08, 0.16),
          xlim = c(0, 30), axes = FALSE, xaxs = "i")
  axis(1)
  axis(2, las = 1)
  box(bty = "l")
  matlines(gamma_grid, t(ar), lty = 1, lwd = 2, col = "grey55")
  abline(h = c(1, 0), lty = 2, col = "black", lwd = 1.5)
  abline(h = ar_limit$coefficients, lty = 2, col = "grey55", lwd = 1.5)
  add_legend <- if (screen) screen_legend else function(...) {
    legend("bottom", inset = c(0, -0.48), xpd = TRUE, ...)
  }
  add_legend(bty = "n", ncol = 4,
         legend = expression(
           hat(beta)[gamma * "," * 1], hat(beta)[gamma * "," * 2],
           beta[gamma * "," * 1]^scriptscriptstyle(plain("AR")), beta[gamma * "," * 2]^scriptscriptstyle(plain("AR")),
           beta[scriptscriptstyle(plain("CP")) * "," * 1], beta[scriptscriptstyle(plain("CP")) * "," * 2],
           beta[infinity * "," * 1]^scriptscriptstyle(plain("AR")), beta[infinity * "," * 2]^scriptscriptstyle(plain("AR"))
         ),
         col = c("black", "black", "grey55", "grey55",
                 "black", "black", "grey55", "grey55"),
         lty = c(rep(1, 4), rep(2, 4)), lwd = 2, cex = 0.9)
})
# Sample limits of the two coefficient paths ----
coefficient_limits <- cbind(
  "Causal regularization" = cr_limit,
  "Anchor regression" = ar_limit$coefficients
)
rownames(coefficient_limits) <- colnames(X)
cat("Example 4 (Section 3.4), Figure 6b. Coefficient limits as gamma tends to infinity:\n")
print(coefficient_limits)
