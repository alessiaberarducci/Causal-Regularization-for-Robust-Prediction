fit_basis_cross_validation_exact <- function(
    model_data, candidate_indices = seq_along(gamma_grid)) {
  candidate_indices <- sort(unique(as.integer(candidate_indices)))
  if (!length(candidate_indices) ||
      any(candidate_indices < 1L | candidate_indices > length(gamma_grid))) {
    stop("Invalid exact-CV gamma candidate indices.")
  }
  candidate_gamma <- gamma_grid[candidate_indices]
  set.seed(123)
  fold_e <- split_idx(fold_count, nrow(model_data$Xe))
  fold_o <- split_idx(fold_count, nrow(model_data$Xo))
  training_components <- validation_components <- vector("list", fold_count)

  for (fold_index in seq_len(fold_count)) {
    training_data <- subset_data(
      model_data, fold_e != fold_index, fold_o != fold_index
    )
    validation_data <- subset_data(
      model_data, fold_e == fold_index, fold_o == fold_index
    )
    training_matrices <- build_matrices(training_data)
    validation_matrices <- build_matrices(validation_data)
    training_components[[fold_index]] <- list(
      matrices = training_matrices,
      beta_cp = symmetric_pseudoinverse_solve(
        training_matrices$Gdelta, training_matrices$Zdelta
      )
    )
    validation_components[[fold_index]] <- list(
      Gdelta_plus = validation_matrices$Gdelta_plus,
      beta_cp = drop(symmetric_pseudoinverse_solve(
        validation_matrices$Gdelta, validation_matrices$Zdelta
      ))
    )
  }

  mean_validation_risk <- vapply(candidate_gamma, function(gamma) {
    fold_risk <- vapply(seq_len(fold_count), function(fold_index) {
      training_component <- training_components[[fold_index]]
      training_matrices <- training_component$matrices
      beta_hat <- drop(symmetric_pseudoinverse_solve(
        training_matrices$Gplus + gamma * training_matrices$Gdelta_plus,
        training_matrices$Zplus + gamma *
          training_matrices$Gdelta_plus %*% training_component$beta_cp
      ))
      validation_component <- validation_components[[fold_index]]
      beta_difference <- beta_hat - validation_component$beta_cp
      drop(
        t(beta_difference) %*% validation_component$Gdelta_plus %*%
          beta_difference
      )
    }, numeric(1))
    mean(fold_risk)
  }, numeric(1))

  best_index <- which.min(mean_validation_risk)
  list(
    gamma = candidate_gamma[best_index],
    validation_risk = mean_validation_risk[best_index],
    grid_indices = candidate_indices,
    candidate_risk = mean_validation_risk
  )
}

fit_basis_cross_validation_fast <- function(model_data) {
  set.seed(123)
  fold_e <- split_idx(fold_count, nrow(model_data$Xe))
  fold_o <- split_idx(fold_count, nrow(model_data$Xo))
  mean_validation_risk <- numeric(length(gamma_grid))

  for (fold_index in seq_len(fold_count)) {
    training_data <- subset_data(
      model_data, fold_e != fold_index, fold_o != fold_index
    )
    validation_data <- subset_data(
      model_data, fold_e == fold_index, fold_o == fold_index
    )
    training_matrices <- build_matrices(training_data)
    validation_matrices <- build_matrices(validation_data)
    training_beta_cp <- symmetric_pseudoinverse_solve(
      training_matrices$Gdelta, training_matrices$Zdelta
    )
    validation_beta_cp <- drop(symmetric_pseudoinverse_solve(
      validation_matrices$Gdelta, validation_matrices$Zdelta
    ))
    beta_by_gamma <- gamma_solution_matrix(
      training_matrices, training_beta_cp
    )
    beta_difference <- sweep(
      beta_by_gamma, 1L, validation_beta_cp, "-"
    )
    mean_validation_risk <- mean_validation_risk + colSums(
      beta_difference * (validation_matrices$Gdelta_plus %*% beta_difference)
    ) / fold_count
  }

  best_index <- which.min(mean_validation_risk)
  list(
    gamma = gamma_grid[best_index],
    validation_risk = mean_validation_risk[best_index],
    mean_validation_risk = mean_validation_risk
  )
}

fit_basis_cross_validation_hybrid <- function(model_data) {
  fast_result <- fit_basis_cross_validation_fast(model_data)
  coarse_indices <- seq(1L, length(gamma_grid), by = 10L)
  fast_candidate_indices <- head(
    order(fast_result$mean_validation_risk), 20L
  )
  initial_indices <- sort(unique(c(
    coarse_indices, fast_candidate_indices,
    which(gamma_grid == 0), length(gamma_grid)
  )))
  initial_exact <- fit_basis_cross_validation_exact(
    model_data, initial_indices
  )
  refinement_indices <- which(
    abs(gamma_grid - initial_exact$gamma) <= 0.1 + 1e-12
  )
  new_refinement_indices <- setdiff(refinement_indices, initial_indices)

  if (!length(new_refinement_indices)) return(initial_exact)
  refined_exact <- fit_basis_cross_validation_exact(
    model_data, new_refinement_indices
  )
  combined_indices <- c(
    initial_exact$grid_indices, refined_exact$grid_indices
  )
  combined_risk <- c(
    initial_exact$candidate_risk, refined_exact$candidate_risk
  )
  best <- which.min(combined_risk)
  list(
    gamma = gamma_grid[combined_indices[best]],
    validation_risk = combined_risk[best],
    grid_indices = combined_indices,
    candidate_risk = combined_risk
  )
}
