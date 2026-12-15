# Section 4.1, Figure 7. Plot the RPE1 test MSE differences and report the largest reduction.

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

source("code/functions/datautil.R", local = TRUE)
source("code/functions/cd.R", local = TRUE)
source("code/functions/ols.R", local = TRUE)
source("code/functions/cross_valid_fun_n.R", local = TRUE)
source("code/functions/rpe_robust_functions.R", local = TRUE)
source("code/functions/visualizations.R", local = TRUE)

dat <- read.csv("data/dataset_rpe.csv", check.names = FALSE)
rna_output_directory <- "output/rna"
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

mse_reduction <- test_risks$OLS - test_risks$CV
max_reduction <- max(mse_reduction)
genes_at_max <- test_risks$environment[mse_reduction == max_reduction]
cat(sprintf(
  "The largest observed reduction in MSE (OLS minus CR) is %.4f for the intervention targeting %s.\n",
  max_reduction, paste(genes_at_max, collapse = ", ")
))
