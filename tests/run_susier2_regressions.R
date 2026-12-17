# Exercise the installed pipeline with small, known inputs.
benchmark_library <- Sys.getenv("BENCH_LIBRARY")
if (nzchar(benchmark_library)) .libPaths(c(benchmark_library, .libPaths()))
args <- commandArgs(trailingOnly = TRUE)
repo_dir <- normalizePath(if (length(args)) args[[1L]] else getwd(), mustWork = TRUE)
if (!nzchar(Sys.getenv("SUSIER_FUNCTIONS_PATH"))) {
  Sys.setenv(SUSIER_FUNCTIONS_PATH = file.path(repo_dir, "R", "utils"))
}
scripts_dir <- Sys.getenv("SUSIER_SCRIPTS_PATH", file.path(repo_dir, "R", "scripts"))
source(file.path(scripts_dir, "run_pgen_susie_batch.R"))
source(file.path(repo_dir, "tests", "test_helpers.R"))
source(file.path(repo_dir, "tests", "test_susier2_input_validation.R"))
source(file.path(repo_dir, "tests", "test_additional_genotype_inputs.R"))
source(file.path(repo_dir, "tests", "test_susier2_merged_fit.R"))
run_susier2_input_validation_tests(repo_dir)
run_additional_genotype_input_tests(repo_dir)
run_susier2_merged_fit_tests()
