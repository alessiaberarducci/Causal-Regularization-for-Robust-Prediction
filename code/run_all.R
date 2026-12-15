# Run from the repository root.

run_paper <- function(parts = c("simulations", "rna", "chamber")) {
  jobs <- list(
    simulations = file.path("code", "simulations", c(
      "example_2_6_1.R", "example_2_6_2.R", "example_3_3_1.R",
      "example_3_3_2.R", "example_4_anchor_regression.R"
    )),
    rna = "code/run_gene_analysis.R",
    chamber = "code/run_chamber.R"
  )
  if (!all(parts %in% names(jobs))) stop("Choose simulations, rna or chamber.")

  for (script in unlist(jobs[intersect(names(jobs), parts)], use.names = FALSE)) {
    message("Running ", script)
    source(script, local = new.env(parent = environment(run_paper)))
  }
}

parts <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(parts)) run_paper(parts) else run_paper()
