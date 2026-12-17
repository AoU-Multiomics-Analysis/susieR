# Check additional features before a per-gene subset can hide a malformed cell.
run_additional_genotype_input_tests <- function(repo_dir) {
  suppressPackageStartupMessages(library(dplyr))
  source(file.path(repo_dir, "tests", "test_helpers.R"), local = TRUE)
  functions_path <- Sys.getenv("SUSIER_FUNCTIONS_PATH", file.path(repo_dir, "R", "utils"))
  source(file.path(functions_path, "ImportFunctions.R"), local = TRUE)
  directory <- tempfile("additional-genotypes-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  additional <- file.path(directory, "additional genotypes.bed")
  header <- "variant\ttrait\ttype\t001\tX123\t123\tNA"
  rows <- c("0001\ttrait1\tSV\t0\t.\t-1\t1e-1",
            "0002\ttrait2\tSV\t1\t-1\t0\tNA",
            "0003\ttrait1\tSV\t2\t1\t\t3.5",
            "0004\t001\tSV\t-2\t0\t1\t2")
  writeLines(c(header, rows), additional)
  expected <- matrix(c(0, NA, -1, .1, 2, 1, NA, 3.5), byrow = TRUE, nrow = 2L,
                     dimnames = list(c("0001", "0003"), c("001", "X123", "123", "NA")))
  run_named_test("additional genotypes retain numeric values and literal identifiers", {
    raw <- ImportAdditionalGenotypes(additional)
    expect_identical_value(raw$phenotype_id, c("trait1", "trait2", "trait1", "001"))
    expect_identical_value(additionalGenotypesForGene(raw, "trait1"), expected)
    other <- additionalGenotypesForGene(raw, "001")
    expect_identical_value(as.vector(other), c(-2, 0, 1, 2))
    empty <- additionalGenotypesForGene(raw, "absent")
    stopifnot(is.numeric(empty), identical(dim(empty), c(0L, 4L)),
              identical(colnames(empty), colnames(expected)))
  })
  run_named_test("the legacy additional input path uses the same numeric calls", {
    bed <- file.path(directory, "traits.bed")
    cov <- file.path(directory, "covariates.tsv")
    qtl <- file.path(directory, "qtl.tsv")
    writeLines(c("#chr\tstart\tend\tphenotype_id\t001\tX123\t123\tNA",
                 "1\t100\t101\ttrait1\t4\t3\t2\t1"), bed)
    writeLines(c("ID\t001\tX123\t123\tNA", "pc1\t9\t3\t2\t1", "pc2\t8\t2\t4\t0"), cov)
    writeLines(c("phenotype_id\tqval", "trait1\t0.01"), qtl)
    data <- LoadData(list(expression_matrix = bed, phenotype_list = qtl,
      covariates = cov, genotype_matrix = "unused.pgen", cisdistance = 100L,
      genotype_sample_ids = colnames(expected), AdditionalGenotypesBed = additional))
    expect_identical_value(data$additional_genotypes, expected)
  })
  run_named_test("malformed and nonfinite dosages fail before feature selection", {
    for (token in c("unexpected", "1x", "1e-", "0x1", "Inf", "NaN", "1e999")) {
      writeLines(c(header, rows, paste("0005", "other", "SV", "0", token, "1", "0",
                                      sep = "\t")), additional)
      expect_error_message(ImportAdditionalGenotypes(additional), "Invalid additional genotype")
    }
  })
  run_named_test("duplicate or blank sample IDs are rejected before name repair", {
    for (sample in c("X123", "", "  ", "variant_id")) {
      writeLines(c(sub("001", sample, header), rows), additional)
      expect_error_message(ImportAdditionalGenotypes(additional), "Additional genotype sample IDs")
    }
  })
  run_named_test("incomplete metadata or truncated genotype rows are rejected", {
    for (row in c("\ttrait1\tSV\t0\t1\t2\t3", "0002\t \tSV\t0\t1\t2\t3")) {
      writeLines(c(header, row), additional)
      expect_error_message(ImportAdditionalGenotypes(additional), "nonempty variant and phenotype")
    }
    writeLines(c(header, "0002\ttrait1\tSV\t0\t1\t2"), additional)
    expect_error_message(suppressWarnings(ImportAdditionalGenotypes(additional)),
                         "three metadata fields")
  })
}
