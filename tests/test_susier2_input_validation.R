run_susier2_input_validation_tests <- function(repo_dir) {
  suppressPackageStartupMessages(library(dplyr))
  source(file.path(repo_dir, "tests", "test_helpers.R"), local = TRUE)
  functions_path <- Sys.getenv("SUSIER_FUNCTIONS_PATH",
                               unset = file.path(repo_dir, "R", "utils"))
  source(file.path(functions_path, "ImportFunctions.R"), local = TRUE)
  source(file.path(functions_path, "PgenBatchFunctions.R"), local = TRUE)
  source(file.path(functions_path, "SusieFunctions.R"), local = TRUE)
  root <- tempfile("susier2-inputs-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  qtl <- file.path(root, "qtl.tsv")
  bed <- file.path(root, "traits.bed")
  variants <- file.path(root, "variants.tsv")

  run_named_test("QTL selection uses numeric q-values and excludes missing values", {
    ids <- sprintf("%04d", 1:7)
    values <- c("1e-08", "0.01", "5E-2", "NA", "", "0", "1")
    writeLines(c("phenotype_id\tqval\tpval_beta",
                 paste(ids, values, "0.001", sep = "\t")), qtl)
    writeLines(c("#chr\tstart\tend\tphenotype_id\tS1",
                 paste("chr1", 1:7, 2:8, ids, 1, sep = "\t")), bed)
    parsed <- importQtlmapPermutedPvalues(qtl)
    expected <- c(1e-8, 0.01, 0.05, NA_real_, NA_real_, 0, 1)
    expect_identical_value(parsed$qval, expected, "numeric q-values")
    expect_identical_value(parsed$p_fdr, expected, "FDR values")
    expect_identical_value(parsed$group_id, ids, "trait IDs")
    plan <- planPgenBatches(bed, qtl, "chr1", 5, file.path(root, "plan"))
    selected <- readr::read_tsv(plan$expected_outcomes,
      col_types = readr::cols(.default = readr::col_character()))
    expect_identical_value(selected$phenotype_id, ids[c(1, 2, 6)], "selected traits")
  })
  run_named_test("compressed QTL tables keep numeric q-values when all values are missing", {
    compressed <- paste0(qtl, ".gz")
    readr::write_lines(c("phenotype_id\tqval", "t1\tNA", "t2\t"), compressed)
    parsed <- importQtlmapPermutedPvalues(compressed)
    expect_identical_value(parsed$p_fdr, c(NA_real_, NA_real_), "missing q-values")
    writeLines(c("phenotype_id qval", "t1 0.01"), qtl)
    expect_identical_value(importQtlmapPermutedPvalues(qtl)$p_fdr, 0.01,
                           "space-delimited q-value")
  })
  run_named_test("invalid q-values stop selection before the planner writes results", {
    for (value in c(".", "NaN", "Inf", "1e-", "1e-4bad", "-0.001", "1.01")) {
      writeLines(c("phenotype_id\tqval", "0001\t1e-08", "0002\t0.01",
                   paste("0003", value, sep = "\t")), qtl)
      expect_error_message(importQtlmapPermutedPvalues(qtl), "Invalid qval at data row 3")
    }
    output <- file.path(root, "invalid")
    expect_error_message(planPgenBatches(bed, qtl, "chr1", 5, output), "Invalid qval")
    stopifnot(!dir.exists(output))
    writeLines(c("phenotype_id\tpval_beta", "0001\t0.01"), qtl)
    expect_error_message(importQtlmapPermutedPvalues(qtl), "qval")
    writeLines(c("phenotype_id\tqval\tqval", "0001\t0.01\t0.05"), qtl)
    expect_error_message(importQtlmapPermutedPvalues(qtl), "qval")
    writeLines(c("phenotype_id\tqval", "0001\t0.01\t0.05"), qtl)
    expect_error_message(importQtlmapPermutedPvalues(qtl), "header width")
  })
  run_named_test("variant lists retain the first ID with and without a header", {
    ids <- c("chr1_101_A_C", "chr1_103_T_G")
    for (header in list(NULL, "variant", "variants", "variant_id", "ID", "SNP")) {
      for (requested in list(ids[1], ids)) {
        writeLines(c(header, requested), variants)
        expect_identical_value(ImportVariantList(variants), requested, "variant IDs")
      }
    }
  })
  run_named_test("empty and malformed variant lists fail before filtering", {
    for (rows in list(character(), "variant", c("variant", "NA"),
                      c("variant", "chr1_101_A_C\t1"),
                      c("variant\textra", "chr1_101_A_C\t1"))) {
      writeLines(rows, variants)
      expect_error_message(ImportVariantList(variants), "VariantList")
    }
  })
  run_named_test("a single headerless variant takes precedence over ancestry MAF", {
    calls <- matrix(c(1, 2, 0, 0), nrow = 2L,
                    dimnames = list(c("chr1_101_A_C", "chr1_103_T_G"), c("s1", "s2")))
    ancestry <- tibble::tibble(research_id = c("s1", "s2"), ancestry_pred_other = "A")
    writeLines("chr1_101_A_C", variants)
    expect_error_message(filterMAF(calls, NULL, 0.3), "MAF requires Ancestry")
    expect_identical_value(filterMAF(calls, ancestry, 0.3), calls[2, , drop = FALSE])
    for (metadata in list(NULL, ancestry)) {
      expect_identical_value(filterMAF(calls, metadata, 0.3, variants),
                             calls[1, , drop = FALSE])
    }
  })
  run_named_test("list and MAF selection preserve physical rows and literal sample IDs", {
    ids <- c("chr1_101_A_C", "chr1_101_A_C", "chr1_102_G_T")
    calls <- rbind(c(0, 1, -1, 0), c(1, 0, NA, 0), c(0, 0, -1, 2))
    dimnames(calls) <- list(ids, c("001", "1", "X1", "NA"))
    writeLines(ids[1], variants)
    expect_identical_value(filterMAF(calls, variant_list = variants),
                           calls[1:2, , drop = FALSE])
    path <- file.path(root, "ancestry.tsv")
    writeLines(c("research_id\tancestry_pred_other", "X1\tA", "NA\toth",
                 "1\tA", "001\tB"), path)
    ancestry <- LoadAncestryData(path)
    expect_identical_value(ancestry$research_id, c("X1", "NA", "1", "001"))
    expect_identical_value(filterMAF(calls, ancestry, 0.3), calls[1:2, , drop = FALSE])
    expect_error_message(filterMAF(calls, dplyr::bind_rows(ancestry, ancestry), .1), "unique")
  })
}
