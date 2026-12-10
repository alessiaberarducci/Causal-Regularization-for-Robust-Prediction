# Source this file in RStudio or pass its path to Rscript --vanilla.
paper_root <- local({
  # Rscript supplies --file. When source() is nested, use the innermost source file.
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script <- if (length(file_arg)) sub("^--file=", "", file_arg[1L]) else "code/run_all.R"
  # R may encode spaces in --file as ~+~.
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  for (i in rev(seq_len(sys.nframe()))) {
    caller <- sys.function(i)
    if (identical(caller, base::source) || identical(caller, base::sys.source)) {
      frame <- sys.frame(i)
      path <- if (identical(caller, base::source)) frame$ofile else frame$file
      if (is.character(path) && length(path) == 1L) {
        script <- if (isTRUE(frame$chdir)) basename(path) else path
        break
      }
    }
  }
  dirname(dirname(normalizePath(script, mustWork = TRUE)))
})

run_paper <- function(parts = c("simulations", "rna", "chamber")) {
  jobs <- list(
    simulations = file.path("code", "simulations", c(
      "example_2_6_1.R", "example_2_6_2.R", "example_3_2_1.R",
      "example_3_2_2.R", "example_3_2_3.R", "example_4_anchor_regression.R"
    )),
    rna = "code/run_gene_analysis.R",
    chamber = "code/run_chamber.R"
  )
  if (!all(parts %in% names(jobs))) stop("Choose simulations, rna or chamber.")

  previous_dir <- setwd(paper_root)
  on.exit(setwd(previous_dir), add = TRUE)

  for (script in unlist(jobs[intersect(names(jobs), parts)], use.names = FALSE)) {
    message("Running ", script)
    source(script, local = new.env(parent = environment(run_paper)))
  }
}

parts <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(parts)) run_paper(parts) else run_paper()
