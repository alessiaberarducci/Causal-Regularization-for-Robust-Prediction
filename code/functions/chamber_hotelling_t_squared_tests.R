chamber_covariance_pseudoinverse <- function(covariance) {
  covariance <- 0.5 * (covariance + t(covariance))
  decomposition <- eigen(covariance, symmetric = TRUE)
  eigenvalue_scale <- max(abs(decomposition$values))
  if (!is.finite(eigenvalue_scale) || eigenvalue_scale == 0) {
    return(list(inverse = matrix(0, nrow(covariance), ncol(covariance)), rank = 0L))
  }
  cutoff <- max(dim(covariance)) * .Machine$double.eps * eigenvalue_scale
  retained <- decomposition$values > cutoff
  if (!any(retained)) {
    return(list(inverse = matrix(0, nrow(covariance), ncol(covariance)), rank = 0L))
  }
  retained_vectors <- decomposition$vectors[, retained, drop = FALSE]
  inverse <- sweep(
    retained_vectors, 2, decomposition$values[retained], "/"
  ) %*% t(retained_vectors)
  list(inverse = inverse, rank = sum(retained))
}

compute_chamber_hotelling_t_squared_tests <- function(
    beta_ols, covariance_ols, beta_cv, covariance_cv,
    coefficient_groups, direct_causes, residual_degrees_of_freedom,
    significance_level = 0.05) {
  parameter_count <- length(beta_ols)
  if (length(beta_cv) != parameter_count ||
      any(dim(covariance_ols) != c(parameter_count, parameter_count)) ||
      any(dim(covariance_cv) != c(parameter_count, parameter_count))) {
    stop("Coefficient and covariance dimensions do not agree.")
  }
  if (is.null(names(coefficient_groups)) || any(!nzchar(names(coefficient_groups)))) {
    stop("coefficient_groups must be a named list of column indices.")
  }
  if (!is.finite(residual_degrees_of_freedom) ||
      residual_degrees_of_freedom <= 0) {
    stop("residual_degrees_of_freedom must be positive.")
  }
  if (!is.finite(significance_level) || significance_level <= 0 ||
      significance_level >= 1) {
    stop("significance_level must be strictly between 0 and 1.")
  }

  estimator_test <- function(beta, covariance, indices) {
    coefficient_block <- beta[indices]
    covariance_block <- covariance[indices, indices, drop = FALSE]
    covariance_solution <- chamber_covariance_pseudoinverse(covariance_block)
    effective_terms <- covariance_solution$rank
    if (effective_terms == 0L) {
      return(c(
        statistic = NA_real_, effective_terms = 0,
        f_statistic = NA_real_, p_value = NA_real_
      ))
    }
    statistic <- max(drop(
      t(coefficient_block) %*% covariance_solution$inverse %*%
        coefficient_block
    ), 0)
    f_statistic <- statistic / effective_terms
    c(
      statistic = statistic,
      effective_terms = effective_terms,
      f_statistic = f_statistic,
      p_value = stats::pf(
        f_statistic,
        df1 = effective_terms,
        df2 = residual_degrees_of_freedom,
        lower.tail = FALSE
      )
    )
  }

  result <- do.call(rbind, lapply(names(coefficient_groups), function(variable) {
    indices <- sort(unique(as.integer(coefficient_groups[[variable]])))
    if (!length(indices) || any(indices < 1L | indices > parameter_count)) {
      stop("Invalid coefficient group for ", variable, ".")
    }
    ols <- estimator_test(beta_ols, covariance_ols, indices)
    cv <- estimator_test(beta_cv, covariance_cv, indices)
    data.frame(
      variable = variable,
      terms = length(indices),
      OLS_T2 = ols[["statistic"]],
      OLS_effective_terms = ols[["effective_terms"]],
      OLS_F = ols[["f_statistic"]],
      OLS_p = ols[["p_value"]],
      CV_T2 = cv[["statistic"]],
      CV_effective_terms = cv[["effective_terms"]],
      CV_F = cv[["f_statistic"]],
      CV_p = cv[["p_value"]],
      is_direct_cause = variable %in% direct_causes,
      row.names = NULL
    )
  }))

  result$OLS_reject <- result$OLS_p < significance_level
  result$CV_reject <- result$CV_p < significance_level

  result <- result[order(result$CV_p, result$OLS_p), , drop = FALSE]
  attr(result, "significance_level") <- significance_level
  attr(result, "residual_degrees_of_freedom") <- residual_degrees_of_freedom
  result
}
