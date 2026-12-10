# Coefficient paths and pointwise Monte Carlo uncertainty bands.

estimate_beta_path_ci <- function(data, gamma_grid) {
  m <- build_matrices(data)
  beta_cd <- drop(compute_cd(m))

  vapply(gamma_grid, function(gamma) {
    drop(solve(
      m$Gplus + gamma * m$Gdelta_plus,
      m$Zplus + gamma * m$Gdelta_plus %*% beta_cd
    ))
  }, numeric(m$p))
}

beta_path_confidence_intervals <- function(
    simulate_data, n, gamma_grid, repetitions = 500,
    level = 0.95, seed = 2026, return_draws = FALSE) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    previous_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  first_path <- estimate_beta_path_ci(simulate_data(n), gamma_grid)
  p <- nrow(first_path)
  draws <- array(
    NA_real_,
    dim = c(repetitions, p, length(gamma_grid))
  )
  draws[1, , ] <- first_path

  if (repetitions > 1) {
    for (b in 2:repetitions) {
      draws[b, , ] <- estimate_beta_path_ci(
        simulate_data(n), gamma_grid
      )
    }
  }

  alpha <- (1 - level) / 2
  beta_lower <- beta_upper <- matrix(
    NA_real_, nrow = p, ncol = length(gamma_grid)
  )
  for (j in seq_len(p)) {
    bounds <- apply(
      draws[, j, , drop = FALSE],
      3, quantile, probs = c(alpha, 1 - alpha), na.rm = TRUE
    )
    beta_lower[j, ] <- bounds[1, ]
    beta_upper[j, ] <- bounds[2, ]
  }

  result <- list(
    repetitions = repetitions,
    level = level,
    beta_lower = beta_lower,
    beta_upper = beta_upper
  )
  if (return_draws) result$draws <- draws
  result
}
