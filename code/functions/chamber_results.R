build_classification_recap <- function(results, fixed_knots) {
  successful <- results[results$status == "ok", , drop = FALSE]
  gamma_positive <- successful[successful$gamma_CV > 0, , drop = FALSE]
  gamma_zero <- successful[successful$gamma_CV == 0, , drop = FALSE]
  metric_names <- c(
    Sensitivity = "sensitivity",
    Specificity = "specificity",
    Precision = "precision",
    F1 = "F1",
    `Balanced accuracy` = "balanced_accuracy",
    MCC = "MCC"
  )

  mean_metrics <- do.call(rbind, lapply(names(metric_names), function(label) {
    metric <- unname(metric_names[label])
    data.frame(
      Metric = label,
      OLS = mean(successful[[paste0(metric, "_OLS")]], na.rm = TRUE),
      CR = mean(successful[[paste0(metric, "_CV")]], na.rm = TRUE),
      check.names = FALSE
    )
  }))
  row.names(mean_metrics) <- NULL

  positive_gamma_metrics <- do.call(rbind, lapply(names(metric_names), function(label) {
    metric <- unname(metric_names[label])
    data.frame(
      Metric = label,
      OLS = if (nrow(gamma_positive)) {
        mean(gamma_positive[[paste0(metric, "_OLS")]], na.rm = TRUE)
      } else NA_real_,
      CR = if (nrow(gamma_positive)) {
        mean(gamma_positive[[paste0(metric, "_CV")]], na.rm = TRUE)
      } else NA_real_,
      check.names = FALSE
    )
  }))
  row.names(positive_gamma_metrics) <- NULL

  comparison_metrics <- metric_names[c(
    "Precision", "F1", "Balanced accuracy", "MCC"
  )]
  pairwise_comparison <- do.call(
    rbind,
    lapply(names(comparison_metrics), function(label) {
      metric <- unname(comparison_metrics[label])
      difference <- successful[[paste0(metric, "_CV")]] -
        successful[[paste0(metric, "_OLS")]]
      tolerance <- 1e-12
      data.frame(
        Metric = label,
        `CR better` = sum(difference > tolerance, na.rm = TRUE),
        Equal = sum(abs(difference) <= tolerance, na.rm = TRUE),
        `OLS better` = sum(difference < -tolerance, na.rm = TRUE),
        check.names = FALSE
      )
    })
  )
  row.names(pairwise_comparison) <- NULL

  gamma_zero_metrics <- do.call(
    rbind,
    lapply(names(metric_names), function(label) {
      metric <- unname(metric_names[label])
      OLS_values <- gamma_zero[[paste0(metric, "_OLS")]]
      CR_values <- gamma_zero[[paste0(metric, "_CV")]]
      finite_or_missing_equal <-
        (is.na(OLS_values) & is.na(CR_values)) |
        (!is.na(OLS_values) & !is.na(CR_values) &
           abs(OLS_values - CR_values) <= 1e-12)
      data.frame(
        Metric = label,
        `OLS = CV` = if (all(finite_or_missing_equal)) {
          mean(OLS_values, na.rm = TRUE)
        } else {
          NA_real_
        },
        check.names = FALSE
      )
    })
  )
  row.names(gamma_zero_metrics) <- NULL

  list(
    knots = fixed_knots,
    pairs_evaluated = nrow(results),
    successful_pairs = nrow(successful),
    positive_gamma_pairs = sum(successful$gamma_CV > 0),
    gamma_zero_pairs = nrow(gamma_zero),
    desired_pairs = sum(successful$desired_pattern),
    desired_all_direct_pairs = sum(
      successful$desired_pattern & successful$all_direct_found
    ),
    mean_metrics = mean_metrics,
    positive_gamma_metrics = positive_gamma_metrics,
    positive_gamma_results = gamma_positive,
    gamma_zero_metrics = gamma_zero_metrics,
    gamma_zero_results = gamma_zero,
    pairwise_comparison = pairwise_comparison
  )
}

print_classification_recap <- function(recap, digits = 4L) {
  cat("\nCLASSIFICATION RECAP\n")
  cat("Quadratic knots:", paste(recap$knots, collapse = ", "), "\n")
  cat(
    "Successful pairs:", recap$successful_pairs, "/",
    recap$pairs_evaluated, "\n"
  )
  cat("Pairs with gamma_CV > 0:", recap$positive_gamma_pairs, "\n")
  cat("Desired-pattern pairs:", recap$desired_pairs, "\n")
  cat(
    "Desired-pattern pairs finding all direct causes:",
    recap$desired_all_direct_pairs, "\n\n"
  )

  cat("Mean metrics over all successful pairs\n")
  mean_table <- recap$mean_metrics
  mean_table[c("OLS", "CR")] <- round(mean_table[c("OLS", "CR")], digits)
  print(mean_table, row.names = FALSE)

  cat(
    "\nMean metrics for the ", recap$positive_gamma_pairs,
    " pairs with gamma_CV > 0\n", sep = ""
  )
  positive_gamma_table <- recap$positive_gamma_metrics
  positive_gamma_table[c("OLS", "CR")] <- round(
    positive_gamma_table[c("OLS", "CR")], digits
  )
  print(positive_gamma_table, row.names = FALSE)

  cat("\nPairwise comparison over all successful pairs\n")
  print(recap$pairwise_comparison, row.names = FALSE)

  cat(
    "\nMean metrics for the ", recap$gamma_zero_pairs,
    " pairs with gamma_CV = 0\n", sep = ""
  )
  gamma_zero_table <- recap$gamma_zero_metrics
  gamma_zero_table[["OLS = CV"]] <- round(
    gamma_zero_table[["OLS = CV"]], digits
  )
  print(gamma_zero_table, row.names = FALSE)

  invisible(recap)
}

write_chamber_figure_8b_data <- function(screening_results, recap, file) {
  if (any(screening_results$status != "ok")) {
    stop("At least one Chamber pair failed; inspect per-pair results.")
  }
  positive <- recap$positive_gamma_results
  zero <- recap$gamma_zero_results
  if (nrow(positive) < 2L || !nrow(zero)) {
    message("Figure 8(b) and its Welch tests require at least two positive-gamma pairs and one zero-gamma pair.")
    return(invisible(NULL))
  }
  metrics <- c(Sensitivity = "sensitivity", Specificity = "specificity",
               Precision = "precision", `F1 score` = "F1",
               `Balanced accuracy` = "balanced_accuracy", MCC = "MCC")
  figure_data <- data.frame(
    Metric = names(metrics),
    OLS = vapply(metrics, function(m) mean(positive[[paste0(m, "_OLS")]]), 0),
    CR = vapply(metrics, function(m) mean(positive[[paste0(m, "_CV")]]), 0),
    OLS_equals_CR = vapply(metrics, function(m) mean(zero[[paste0(m, "_OLS")]]), 0),
    row.names = NULL
  )
  reported_tests <- do.call(rbind, lapply(c("sensitivity", "specificity"), function(m) {
    test <- t.test(positive[[paste0(m, "_CV")]],
                   positive[[paste0(m, "_OLS")]], paired = FALSE)
    data.frame(metric = m, method = test$method, statistic = unname(test$statistic),
               df = unname(test$parameter), p_value = test$p.value)
  }))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.csv(figure_data, file, row.names = FALSE)
  cat("Figure 8(b) data saved to ", file, "\n", sep = "")
  print(figure_data, digits = 7, row.names = FALSE)
  print(reported_tests, row.names = FALSE)
  cat("Environment pairs:", nrow(screening_results), "total,", nrow(positive),
      "with positive gamma and", nrow(zero), "with zero gamma.\n")
  invisible(figure_data)
}
