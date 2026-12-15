# Section 4.1, Figure 7. Plot the RPE1 test MSE differences.
paper_root <- local({
  # Rscript supplies --file. When source() is nested, use the innermost source file.
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script <- if (length(file_arg)) sub("^--file=", "", file_arg[1L]) else "code/run_gene_analysis.R"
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

first_training <- "non-targeting"
second_training <- c(
  "ENSG00000133112", "ENSG00000075624",
  "ENSG00000187514", "ENSG00000067225"
)

sample_size <- 100L

environment_column <- "interventions"
observed_genes <- c(
  "ENSG00000187514", "ENSG00000075624", "ENSG00000147604",
  "ENSG00000110700", "ENSG00000172757", "ENSG00000133112",
  "ENSG00000067225", "ENSG00000108518", "ENSG00000125691",
  "ENSG00000173812"
)
target_gene <- "ENSG00000173812"
predictor_genes <- setdiff(observed_genes, target_gene)

source(file.path(paper_root, "code/functions/datautil.R"), local = TRUE)
source(file.path(paper_root, "code/functions/cd.R"), local = TRUE)
source(file.path(paper_root, "code/functions/ols.R"), local = TRUE)
source(file.path(paper_root, "code/functions/cross_valid_fun_n.R"), local = TRUE)
source(file.path(paper_root, "code/functions/rpe_robust_functions.R"), local = TRUE)
source(file.path(paper_root, "code/functions/visualizations.R"), local = TRUE)

dat <- read.csv(file.path(paper_root, "data/dataset_rpe.csv"), check.names = FALSE)
rna_output_directory <- file.path(paper_root, "output", "rna")
dat <- filter_environments(dat, environment_column, minimum_cells = 100)
available_environments <- unique(as.character(dat[[environment_column]]))

training_interventions <- c(first_training, second_training)

training <- make_two_environment_data(
  dat, environment_column, first_training, second_training,
  predictor_genes, target_gene
)
full_training <- training$data

test_environments <- setdiff(
  available_environments,
  c(training_interventions, target_gene)
)

test_risks <- compute_rpe_subsample_risks(
  full_training, dat, test_environments, environment_column,
  predictor_genes, target_gene, sample_size
)

dir.create(rna_output_directory, recursive = TRUE, showWarnings = FALSE)
write_mse_difference_histogram(
  test_risks,
  file.path(rna_output_directory, "rpe_OLS_minus_CR_MSE_histogram_n100_alternative_n2.pdf")
)
