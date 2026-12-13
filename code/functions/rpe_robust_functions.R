# RNA preprocessing, estimation, and prediction risk.

filter_environments <- function(data, environment_column, minimum_cells = 100) {
  environment <- as.character(data[[environment_column]])
  counts <- table(environment)
  keep <- names(counts)[counts >= minimum_cells]
  data[environment %in% setdiff(keep, "excluded"), , drop = FALSE]
}

make_two_environment_data <- function(
    data, environment_column, first_environments, second_environments,
    predictor_genes, target_gene) {
  overlap <- intersect(first_environments, second_environments)
  if (length(overlap) > 0L) {
    stop("The two training environments contain overlapping interventions.")
  }

  available <- unique(as.character(data[[environment_column]]))
  missing <- setdiff(c(first_environments, second_environments), available)
  if (length(missing) > 0L) {
    stop("Training interventions not found: ", paste(missing, collapse = ", "))
  }

  first <- data[
    data[[environment_column]] %in% first_environments, , drop = FALSE
  ]
  second <- data[
    data[[environment_column]] %in% second_environments, , drop = FALSE
  ]
  list(
    data = list(
      Xe = as.matrix(first[, predictor_genes, drop = FALSE]),
      ye = as.numeric(first[[target_gene]]),
      Xo = as.matrix(second[, predictor_genes, drop = FALSE]),
      yo = as.numeric(second[[target_gene]])
    ),
    first = first,
    second = second,
    first_environments = first_environments,
    second_environments = second_environments
  )
}

compute_common_centering <- function(data) {
  x_center <- 0.5 * (
    colMeans(data$Xe) + colMeans(data$Xo)
  )
  y_center <- 0.5 * (mean(data$ye) + mean(data$yo))
  list(
    data = list(
      Xe = sweep(data$Xe, 2, x_center, "-"),
      ye = data$ye - y_center,
      Xo = sweep(data$Xo, 2, x_center, "-"),
      yo = data$yo - y_center
    ),
    x_center = x_center,
    y_center = y_center
  )
}

apply_common_centering <- function(data, centering) {
  list(
    Xe = sweep(data$Xe, 2, centering$x_center, "-"),
    ye = data$ye - centering$y_center,
    Xo = sweep(data$Xo, 2, centering$x_center, "-"),
    yo = data$yo - centering$y_center
  )
}

centered_cross_validation <- function(data, estimators, fold_assignment) {
  fold_e <- fold_assignment$environment_e
  fold_o <- fold_assignment$environment_o
  folds <- length(unique(fold_e))
  gamma_values <- as.numeric(names(estimators))
  foldwise <- matrix(
    NA_real_, nrow = folds, ncol = length(gamma_values),
    dimnames = list(NULL, names(estimators))
  )

  for (fold in seq_len(folds)) {
    raw_training <- subset_data(data, fold_e != fold, fold_o != fold)
    raw_validation <- subset_data(data, fold_e == fold, fold_o == fold)
    centering <- compute_common_centering(raw_training)
    training <- centering$data
    validation <- apply_common_centering(raw_validation, centering)

    training_moments <- build_matrices(training)
    beta_cp <- drop(compute_cd(training_moments))
    beta_path <- vapply(gamma_values, function(gamma) {
      drop(solve(
        training_moments$Gplus +
          gamma * training_moments$Gdelta_plus,
        training_moments$Zplus +
          gamma * training_moments$Gdelta_plus %*% beta_cp
      ))
    }, numeric(training_moments$p))

    validation_moments <- build_matrices(validation)
    validation_cp <- drop(compute_cd(validation_moments))
    beta_difference <- sweep(beta_path, 1, validation_cp, "-")
    foldwise[fold, ] <- colSums(
      beta_difference *
        (validation_moments$Gdelta_plus %*% beta_difference)
    )
  }

  mean_loss <- colMeans(foldwise)
  best <- which.min(mean_loss)
  list(
    best_gamma = names(estimators)[best],
    mean_loss = mean_loss,
    foldwise_loss = foldwise,
    fold_assignment = fold_assignment
  )
}

recover_intercept <- function(beta, centering) {
  drop(centering$y_center - crossprod(centering$x_center, beta))
}

compute_environment_risk <- function(
    data, beta, predictor_genes, target_gene, intercept = 0) {
  X <- as.matrix(data[, predictor_genes, drop = FALSE])
  y <- as.numeric(data[[target_gene]])
  complete <- complete.cases(X, y)
  if (!any(complete)) return(NA_real_)
  prediction <- intercept +
    X[complete, , drop = FALSE] %*% beta[predictor_genes]
  mean((y[complete] - prediction)^2)
}

compute_test_risks <- function(
    data, environments, environment_column, beta_ols, beta_cv,
    predictor_genes, target_gene, intercept_ols = 0, intercept_cv = 0) {
  result <- lapply(environments, function(environment) {
    current <- data[data[[environment_column]] == environment, , drop = FALSE]
    data.frame(
      environment = environment,
      n_cells = nrow(current),
      OLS = compute_environment_risk(
        current, beta_ols, predictor_genes, target_gene, intercept_ols
      ),
      CV = compute_environment_risk(
        current, beta_cv, predictor_genes, target_gene, intercept_cv
      )
    )
  })
  result <- do.call(rbind, result)
  result[is.finite(result$OLS) & is.finite(result$CV), , drop = FALSE]
}

compare_training_risks <- function(data, estimates, gamma) {
  rows <- lapply(names(estimates), function(method) {
    beta <- estimates[[method]]
    r_delta <- calc_Rdelta(data, beta)
    r_plus <- in_sample_risk(data, beta)
    data.frame(
      method = method,
      Rdelta_plus = r_delta,
      Rplus = r_plus,
      Rgamma = 0.5 * r_plus + 0.5 * gamma * r_delta
    )
  })
  do.call(rbind, rows)
}

# Fit the full training sample and each nested subsample on the same CV grid.
compare_rpe_subsamples <- function(
    full_training, dat, test_environments, environment_column, predictor_genes,
    target_gene, sample_sizes, membership_tolerance, base_seed = 123L, folds = 10L) {
  if (any(!is.finite(sample_sizes)) || any(sample_sizes < 1L) ||
      any(sample_sizes != as.integer(sample_sizes))) {
    stop("Sample sizes must be positive integers.")
  }
  if (!is.numeric(membership_tolerance) || length(membership_tolerance) != 1L ||
      !is.finite(membership_tolerance) || membership_tolerance < 0) {
    stop("Membership tolerance must be a nonnegative finite number.")
  }
  if (length(sample_sizes) && max(sample_sizes) > min(nrow(full_training$Xe), nrow(full_training$Xo))) {
    stop("The requested sample size exceeds one of the training groups.")
  }
  set.seed(base_seed)
  row_order_e <- sample(seq_len(nrow(full_training$Xe)))
  row_order_o <- sample(seq_len(nrow(full_training$Xo)))

  gamma_grid <- seq(0, 40, by = 0.01)
  estimators <- setNames(lapply(gamma_grid, make_estimator), gamma_grid)

  run_subsample_experiment <- function(sample_size = NULL, full_sample = FALSE) {
    if (full_sample) {
      rows_e <- seq_len(nrow(full_training$Xe))
      rows_o <- seq_len(nrow(full_training$Xo))
      sample_size_e <- length(rows_e)
      sample_size_o <- length(rows_o)
      sample_label <- sprintf(
        "Full sample: n1 = %d, n2 = %d", sample_size_e, sample_size_o
      )
      experiment_seed <- base_seed
    } else {
      rows_e <- row_order_e[seq_len(sample_size)]
      rows_o <- row_order_o[seq_len(sample_size)]
      sample_size_e <- sample_size
      sample_size_o <- sample_size
      sample_label <- sprintf("n = %d", sample_size)
      experiment_seed <- base_seed + sample_size
    }
    raw_training <- subset_data(
      full_training, rows_e = rows_e, rows_o = rows_o
    )
    centering <- compute_common_centering(raw_training)
    centered_training <- centering$data

    set.seed(experiment_seed)
    cv_sizes <- validate_cv_data(raw_training, folds)
    fold_assignment <- list(
      environment_e = split_idx(folds, cv_sizes[["environment_e"]]),
      environment_o = split_idx(folds, cv_sizes[["environment_o"]])
    )
    cv_result <- centered_cross_validation(
      raw_training, estimators, fold_assignment
    )
    gamma_cv <- as.numeric(cv_result$best_gamma)

    training_moments <- moments(centered_training)
    beta_ols <- setNames(
      drop(compute_ols(training_moments)), predictor_genes
    )
    beta_cv <- setNames(
      drop(make_estimator(gamma_cv)(centered_training)), predictor_genes
    )
    beta_rl <- setNames(
      drop(compute_cd(training_moments)), predictor_genes
    )
    intercept_ols <- recover_intercept(beta_ols, centering)
    intercept_cv <- recover_intercept(beta_cv, centering)

    worst_risk <- compare_training_risks(
      centered_training,
      list(OLS = beta_ols, CV = beta_cv),
      gamma_cv
    )
    names(worst_risk)[names(worst_risk) == "Rgamma"] <-
      "worst_risk_Rgamma"
    worst_risk$sample_size <- if (full_sample) NA_integer_ else sample_size
    worst_risk$sample_size_e <- sample_size_e
    worst_risk$sample_size_o <- sample_size_o
    worst_risk$sample_label <- sample_label
    worst_risk$gamma_cv <- gamma_cv

    risks <- compute_test_risks(
      dat, test_environments, environment_column,
      beta_ols, beta_cv, predictor_genes, target_gene,
      intercept_ols = intercept_ols, intercept_cv = intercept_cv
    )

    training_xy_1 <- cbind(centered_training$Xe, centered_training$ye)
    training_xy_2 <- cbind(centered_training$Xo, centered_training$yo)
    joint_genes <- c(predictor_genes, target_gene)
    colnames(training_xy_1) <- joint_genes
    colnames(training_xy_2) <- joint_genes
    M_1 <- crossprod(training_xy_1) / nrow(training_xy_1)
    M_2 <- crossprod(training_xy_2) / nrow(training_xy_2)
    M_plus <- M_1 + M_2
    M_0 <- 0.5 * M_plus

    G_delta_plus <- build_matrices(centered_training)$Gdelta_plus
    G_beta_rl <- drop(G_delta_plus %*% beta_rl)
    M_delta_plus <- rbind(
      cbind(G_delta_plus, G_beta_rl),
      c(G_beta_rl, drop(crossprod(beta_rl, G_beta_rl)))
    )
    dimnames(M_delta_plus) <- dimnames(M_plus)
    M_gamma <- M_0 + 0.5 * gamma_cv * M_delta_plus

    eigenvalues_Mplus <- sort(eigen(M_plus, symmetric = TRUE, only.values = TRUE)$values)
    eigenvalues_Mgamma <- sort(eigen(M_gamma, symmetric = TRUE, only.values = TRUE)$values)
    lambda_min_Mgamma <- min(eigenvalues_Mgamma)

    compute_test_moment <- function(environment) {
      current <- dat[
        as.character(dat[[environment_column]]) == environment,
        , drop = FALSE
      ]
      X <- sweep(
        as.matrix(current[, predictor_genes, drop = FALSE]),
        2, centering$x_center, "-"
      )
      y <- as.numeric(current[[target_gene]]) - centering$y_center
      complete <- complete.cases(X, y)
      XY <- cbind(X[complete, , drop = FALSE], y[complete])
      colnames(XY) <- joint_genes
      crossprod(XY) / nrow(XY)
    }
    test_moments <- setNames(
      lapply(test_environments, compute_test_moment),
      test_environments
    )
    lambda_max_Me <- vapply(test_moments, function(M_e) {
      max(eigen(M_e, symmetric = TRUE, only.values = TRUE)$values)
    }, numeric(1))
    min_eigen_Cgamma <- vapply(test_moments, function(M_test) {
      min(eigen(
        M_gamma - M_test, symmetric = TRUE, only.values = TRUE
      )$values)
    }, numeric(1))

    membership <- data.frame(
      environment = names(test_moments),
      lambda_max_Me = lambda_max_Me,
      lambda_min_Mgamma = lambda_min_Mgamma,
      max_Me_below_min_Mgamma = lambda_max_Me < lambda_min_Mgamma,
      in_Cgamma_zero = min_eigen_Cgamma >= 0,
      minimum_eigenvalue_Cgamma = min_eigen_Cgamma,
      in_Cgamma = min_eigen_Cgamma >= -membership_tolerance,
      row.names = NULL
    )
    result <- merge(risks, membership, by = "environment", sort = FALSE)
    result$sample_size <- if (full_sample) NA_integer_ else sample_size
    result$sample_size_e <- sample_size_e
    result$sample_size_o <- sample_size_o
    result$sample_label <- sample_label
    result$gamma_cv <- gamma_cv
    result$membership_tolerance <- membership_tolerance
    result$class <- factor(
      ifelse(result$in_Cgamma, "Cgamma", "outside"),
      levels = c("outside", "Cgamma")
    )

    list(
      sample_size = if (full_sample) NA_integer_ else sample_size,
      sample_size_e = sample_size_e,
      sample_size_o = sample_size_o,
      sample_label = sample_label,
      experiment_seed = experiment_seed,
      full_sample = full_sample,
      gamma_cv = gamma_cv,
      M_1 = M_1, M_2 = M_2, M_plus = M_plus, M_0 = M_0,
      M_delta_plus = M_delta_plus, M_gamma = M_gamma,
      M_e = test_moments,
      eigenvalues_Mplus = eigenvalues_Mplus,
      eigenvalues_Mgamma = eigenvalues_Mgamma,
      worst_risk = worst_risk,
      data = result
    )
  }

  c(
    list(full = run_subsample_experiment(full_sample = TRUE)),
    setNames(lapply(sample_sizes, run_subsample_experiment), sample_sizes)
  )
}

summarize_rpe_subsamples <- function(experiment_results) {
  do.call(rbind, lapply(experiment_results, function(result) {
    current <- result$data
    worst_risk_ols <- result$worst_risk$worst_risk_Rgamma[
      result$worst_risk$method == "OLS"
    ]
    worst_risk_cv <- result$worst_risk$worst_risk_Rgamma[
      result$worst_risk$method == "CV"
    ]
    data.frame(
      n1 = result$sample_size_e,
      n2 = result$sample_size_o,
      gamma_cv = result$gamma_cv,
      test_environments = nrow(current),
      in_Cgamma = sum(current$in_Cgamma),
      outside_Cgamma = sum(!current$in_Cgamma),
      proportion_CV_better = mean(current$CV < current$OLS),
      worst_risk_OLS = worst_risk_ols,
      worst_risk_CV = worst_risk_cv,
      worst_risk_CV_minus_OLS = worst_risk_cv - worst_risk_ols
    )
  }))
}
