screen_chamber_pairs <- function(pair_indices) {
  threads <- c("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
  previous <- Sys.getenv(threads, unset = NA_character_)
  on.exit({
    Sys.unsetenv(names(previous)[is.na(previous)])
    saved <- previous[!is.na(previous)]
    if (length(saved)) do.call(Sys.setenv, as.list(saved))
  })
  Sys.setenv(
    VECLIB_MAXIMUM_THREADS = "1",
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1"
  )

  default_workers <- if (.Platform$OS.type == "unix") 8L else 1L
  worker_count <- suppressWarnings(as.integer(Sys.getenv(
    "CHAMBER_PAIR_WORKERS", as.character(default_workers)
  )))
  if (is.na(worker_count) || worker_count < 1L) {
    stop("CHAMBER_PAIR_WORKERS must be a positive integer.")
  }
  worker_count <- min(worker_count, nrow(pair_indices))

  cat(
    "Screening ", nrow(pair_indices), " unordered pairs with ", worker_count,
    " worker(s)...\n", sep = ""
  )
  numbered_pairs <- cbind(pair_id = seq_len(nrow(pair_indices)), pair_indices)
  batch_size <- max(8L, worker_count * 5L)
  result_batches <- vector("list", ceiling(nrow(numbered_pairs) / batch_size))
  batch_number <- 0L
  start_time <- proc.time()[["elapsed"]]

  for (batch_start in seq(1L, nrow(numbered_pairs), by = batch_size)) {
    batch_number <- batch_number + 1L
    batch_end <- min(nrow(numbered_pairs), batch_start + batch_size - 1L)
    current_pairs <- split(
      numbered_pairs[batch_start:batch_end, , drop = FALSE],
      seq_len(batch_end - batch_start + 1L)
    )
    current_results <- if (.Platform$OS.type == "unix" && worker_count > 1L) {
      parallel::mclapply(
        current_pairs, screen_pair,
        mc.cores = worker_count, mc.preschedule = TRUE, mc.set.seed = FALSE
      )
    } else {
      lapply(current_pairs, screen_pair)
    }
    result_batches[[batch_number]] <- do.call(rbind, current_results)
    elapsed <- proc.time()[["elapsed"]] - start_time
    cat(
      "SCREEN_PROGRESS ", batch_end, "/", nrow(numbered_pairs),
      " elapsed_seconds=", format(round(elapsed, 1), nsmall = 1), "\n",
      sep = ""
    )
    flush.console()
  }

  screening_results <- do.call(rbind, result_batches)

  screening_results$OLS_equals_CR <- screening_results$gamma_CV == 0
  screening_results$OLS_equals_CR[screening_results$status != "ok"] <- NA
  screening_results <- screening_results[order(
    screening_results$status != "ok",
    -screening_results$desired_pattern,
    -screening_results$all_direct_found,
    -screening_results$specificity_gain_count,
    -screening_results$CV_direct_rejected,
    screening_results$CV_noncauses_rejected,
    screening_results$pair_id
  ), , drop = FALSE]
  row.names(screening_results) <- NULL

  screening_results
}

best_chamber_pair <- function(screening_results, environment_files) {
  desired_results <- screening_results[
    screening_results$status == "ok" & screening_results$desired_pattern,
    , drop = FALSE
  ]
  if (nrow(desired_results)) {
    best <- desired_results[1L, , drop = FALSE]
    best_pair_row <- c(
      best$pair_id,
      match(best$environment_1, environment_files),
      match(best$environment_2, environment_files)
    )
    screen_pair(best_pair_row, retain_table = TRUE)
  } else {
    NULL
  }
}
