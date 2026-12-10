read_chamber_environments <- function(data_directory, required_columns, exclude_ir2_related_environments) {
  environment_files <- sort(list.files(
    data_directory,
    pattern = "^uniform_.*\\.csv$",
    full.names = FALSE
  ))

  environment_files <- setdiff(environment_files, "uniform_reference.csv")
  excluded_environment_files <- character(0)
  if (exclude_ir2_related_environments) {
    excluded_environment_files <- grep(
      "^uniform_(diode|t)_ir_2_.*\\.csv$",
      environment_files,
      value = TRUE
    )
    environment_files <- setdiff(
      environment_files, excluded_environment_files
    )
  }
  if (length(environment_files) < 2L) {
    stop("At least two intervened Chamber environments are required.")
  }

  read_environment <- function(file) {
    current <- read.csv(
      file.path(data_directory, file),
      check.names = FALSE
    )
    missing_columns <- setdiff(required_columns, names(current))
    if (length(missing_columns)) {
      stop(file, " is missing: ", paste(missing_columns, collapse = ", "))
    }
    current <- current[, required_columns, drop = FALSE]
    if (!all(vapply(current, is.numeric, logical(1)))) {
      stop(file, " contains a non-numeric required column.")
    }
    current
  }

  if (length(excluded_environment_files)) {
    cat(
      "Excluding ", length(excluded_environment_files),
      " ir_2-related environments: ",
      paste(excluded_environment_files, collapse = ", "), "\n",
      sep = ""
    )
  }
  cat("Loading ", length(environment_files), " intervened environments...\n", sep = "")
  setNames(
    lapply(environment_files, read_environment),
    environment_files
  )
}

select_chamber_pairs <- function(environment_files) {
  pair_indices <- t(utils::combn(seq_along(environment_files), 2L))
  requested_environment_1 <- Sys.getenv("CHAMBER_PAIR_ENVIRONMENT_1", "")
  requested_environment_2 <- Sys.getenv("CHAMBER_PAIR_ENVIRONMENT_2", "")
  if (nzchar(requested_environment_1) || nzchar(requested_environment_2)) {
    if (!nzchar(requested_environment_1) || !nzchar(requested_environment_2)) {
      stop(
        "CHAMBER_PAIR_ENVIRONMENT_1 and CHAMBER_PAIR_ENVIRONMENT_2 must ",
        "be supplied together."
      )
    }
    requested_indices <- match(
      c(requested_environment_1, requested_environment_2),
      environment_files
    )
    if (anyNA(requested_indices) || requested_indices[1L] == requested_indices[2L]) {
      stop("The requested validation pair is invalid.")
    }
    pair_indices <- matrix(sort(requested_indices), nrow = 1L)
  }
  pair_limit <- suppressWarnings(as.integer(Sys.getenv(
    "CHAMBER_PAIR_LIMIT", as.character(nrow(pair_indices))
  )))
  if (is.na(pair_limit) || pair_limit < 1L) {
    stop("CHAMBER_PAIR_LIMIT must be a positive integer.")
  }
  pair_indices[seq_len(min(pair_limit, nrow(pair_indices))), , drop = FALSE]
}

symmetric_pseudoinverse_solve <- function(matrix, right_hand_side) {
  matrix <- 0.5 * (matrix + t(matrix))
  decomposition <- eigen(matrix, symmetric = TRUE)
  eigenvalue_scale <- max(abs(decomposition$values))
  if (!is.finite(eigenvalue_scale) || eigenvalue_scale == 0) {
    stop("A moment matrix has numerical rank zero.")
  }
  retained <- abs(decomposition$values) >
    pseudoinverse_tolerance * eigenvalue_scale
  if (!any(retained)) stop("A moment matrix has numerical rank zero.")
  retained_vectors <- decomposition$vectors[, retained, drop = FALSE]
  projected_right_hand_side <-
    t(retained_vectors) %*% right_hand_side
  scaled_projection <- sweep(
    projected_right_hand_side,
    1L,
    decomposition$values[retained],
    "/"
  )
  retained_vectors %*% scaled_projection
}

raw_truncated_power_spline_basis <- function(X, knots_by_predictor) {
  expanded <- lapply(seq_len(ncol(X)), function(column_index) {
    x <- X[, column_index]
    polynomial_terms <- vapply(
      1:2,
      function(power) x^power,
      numeric(length(x))
    )
    hinge_terms <- vapply(
      knots_by_predictor[[column_index]],
      function(knot) pmax(x - knot, 0)^2,
      numeric(length(x))
    )
    cbind(polynomial_terms, hinge_terms)
  })
  do.call(cbind, expanded)
}

prepare_pair <- function(environment_1, environment_2) {

  complete_1 <- complete.cases(environment_1[, required_columns, drop = FALSE])
  complete_2 <- complete.cases(environment_2[, required_columns, drop = FALSE])
  environment_1 <- environment_1[complete_1, , drop = FALSE]
  environment_2 <- environment_2[complete_2, , drop = FALSE]

  pooled_predictors <- rbind(
    environment_1[, predictors, drop = FALSE],
    environment_2[, predictors, drop = FALSE]
  )

  predictor_center <- colMeans(pooled_predictors)
  predictor_scale <- vapply(pooled_predictors, stats::sd, numeric(1))
  if (any(!is.finite(predictor_scale) | predictor_scale <= 1e-12)) {
    stop("At least one original predictor has zero numerical variance.")
  }
  response_center <- mean(c(
    environment_1[[target]], environment_2[[target]]
  ))

  standardize_predictors <- function(current) {
    sweep(
      sweep(as.matrix(current[, predictors, drop = FALSE]),
            2L, predictor_center, "-"),
      2L, predictor_scale, "/"
    )
  }
  standardized_1 <- standardize_predictors(environment_1)
  standardized_2 <- standardize_predictors(environment_2)

  knots_by_predictor <- rep(
    list(fixed_knots), length(predictors)
  )
  raw_basis_1 <- raw_truncated_power_spline_basis(
    standardized_1, knots_by_predictor
  )
  raw_basis_2 <- raw_truncated_power_spline_basis(
    standardized_2, knots_by_predictor
  )
  pooled_raw_basis <- rbind(raw_basis_1, raw_basis_2)

  basis_center <- colMeans(pooled_raw_basis)
  basis_scale <- apply(pooled_raw_basis, 2L, stats::sd)
  if (any(!is.finite(basis_scale) | basis_scale <= 1e-12)) {
    stop("At least one spline basis column has zero numerical variance.")
  }
  standardize_basis <- function(raw_basis) {
    sweep(
      sweep(raw_basis, 2L, basis_center, "-"),
      2L, basis_scale, "/"
    )
  }

  model_data <- list(
    Xe = standardize_basis(raw_basis_1),
    ye = environment_1[[target]] - response_center,
    Xo = standardize_basis(raw_basis_2),
    yo = environment_2[[target]] - response_center
  )
  term_counts <- 2L + lengths(knots_by_predictor)

  group_ends <- cumsum(term_counts)
  group_starts <- c(1L, head(group_ends, -1L) + 1L)
  attr(model_data, "coefficient_groups") <- setNames(
    Map(seq.int, group_starts, group_ends), predictors
  )
  model_data
}
