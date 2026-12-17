# Compare the PGEN result with an independent dense fit on the known final cohort.
run_susier2_merged_fit_tests <- function() {
  directory <- tempfile("susier2-merged-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  set.seed(7224L)
  ids <- c("X123", "123", "001", paste0("s", 4:120))
  cohort <- ids[1:100]
  positions <- (1:6) * 10L
  make_calls <- function(pos, samples) {
    matrix(as.double(rbinom(length(pos) * length(samples), 2L, 0.3)), nrow = length(pos),
           dimnames = list(paste0("chr1_", pos, "_A_G"), samples))
  }
  calls <- make_calls(positions, ids)
  extra <- make_calls(70:73, cohort)
  # Each source has one carrier plus one missing call, no carriers plus one
  # missing call, and a completely missing row in the final cohort.
  for (i in 1:2) {
    calls[i, cohort] <- extra[i, ] <- 0
    calls[i, "001"] <- extra[i, "001"] <- NA_real_
  }
  calls[1, "X123"] <- extra[1, "123"] <- 1
  calls[3, cohort] <- extra[3, ] <- NA_real_
  # Stored dosages without a corresponding integer hardcall must survive a merge.
  calls[4, c("s7", "s8", "s9")] <- c(NA_real_, 0.25, 1.25)
  causal <- rownames(extra)[[4]]
  cov <- cbind(pc1 = rnorm(length(ids)), pc2 = rnorm(length(ids)))
  rownames(cov) <- ids
  y <- 1.8 * cov[, 1] + 0.6 * cov[, 2] + rnorm(length(ids), sd = 0.5)
  y[cohort] <- y[cohort] + 2.5 * extra[causal, ]
  psam <- sample(ids)
  paths <- file.path(directory, c("test.pgen", "test.pvar", "test.psam"))
  writer <- pgenlibr::NewPgenWriter(paths[[1]], length(ids), nrow(calls),
                                    nonref_flags = FALSE, dosage_present = TRUE)
  tryCatch({
    for (i in seq_len(nrow(calls))) pgenlibr::AppendDosages(writer, calls[i, psam])
  }, finally = pgenlibr::ClosePgenWriter(writer))
  writeLines(c("#CHROM\tPOS\tID\tREF\tALT",
               paste("1", positions, rownames(calls), "A", "G", sep = "\t")), paths[[2]])
  writeLines(c("#IID", psam), paths[[3]])
  reader <- openPgenReader(paths[[1]], paths[[2]], paths[[3]])
  on.exit(closePgenReader(reader), add = TRUE)
  make_se <- function(order) {
    SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = rbind(trait = y[order])),
      colData = data.frame(sample_id = order, genotype_id = order,
                           row.names = order, qtl_group = "ALL"),
      rowData = data.frame(phenotype_id = "trait", chromosome = "1",
                           phenotype_pos = 40L, row.names = "trait"))
  }
  run_named_test("sample IDs are literal and unique across genotype sources", {
    expect_error_message(finemapPgenPhenotype("trait", make_se(ids), reader, cov, 60L,
      "-9", additional_genotypes = extra), "missing_code")
    merged <- MergeAdditionalGenotypes(calls, extra[, rev(cohort)])
    expect_identical_value(merged, rbind(calls[, cohort], extra), "merged calls")
    expect_error_message(MergeAdditionalGenotypes(calls[, "X123", drop = FALSE],
      extra[, "123", drop = FALSE]), "No overlapping samples")
    expect_error_message(MergeAdditionalGenotypes(calls, extra[, c(1, 1)]), "unique")
  })
  run_named_test("additional features can have fractional or signed values", {
    raw <- rbind(c(1, -1, 0), c(-2, 2, 0), c(.1, .2, NA), c(0, -1, NA))
    expected <- raw[1:3, , drop = FALSE]
    expected[1, 2] <- NA_real_
    expect_identical_value(filterObservedGenotypes(raw, additional_rows = 3L), expected)
  })
  # Select expected variants by physical row. Impute only within the final
  # cohort and adjust both X and y by direct projection with a QR factorization.
  truth <- rbind(calls[c(1, 4:6), cohort], extra[c(1, 4), ])
  x <- apply(truth, 1L, function(row) replace(row, is.na(row), mean(row, na.rm = TRUE)))
  design <- qr(cbind(cov[cohort, ], 1))
  response <- qnorm((rank(y) - 0.5) / length(y))
  direct_fit <- function(predictors) {
    susieR::susie(qr.resid(design, predictors), qr.resid(design, response[cohort]),
      L = 10, estimate_residual_variance = TRUE, estimate_prior_variance = TRUE,
      scaled_prior_variance = 0.1, compute_univariate_zscore = TRUE, min_abs_corr = 0.5)
  }
  reference <- direct_fit(x)
  stopifnot(reference$converged, reference$pip[which(rownames(truth) == causal)] > 0.95,
            length(reference$sets$cs) == 1L)
  fit <- function(label, sample_order, policy, features, expected = reference,
                  members = causal) {
    outcome <- list(phenotype_id = "trait", se = make_se(sample_order),
      covariates = cov[sample(ids), , drop = FALSE], region = "chr1_1_100",
      cis_distance = 60L, additional_genotypes = features[, sample(cohort), drop = FALSE])
    result <- runPgenGene("gene", list(trait = outcome), reader, file.path(directory, label),
                          41L, policy)
    native <- readRDS(result$files[["rds"]])[[1]]
    if (nrow(features)) {
      full <- arrow::read_parquet(result$files[["full"]])
      summary <- arrow::read_parquet(result$files[["summary"]])
      lbf <- arrow::read_parquet(result$files[["lbf"]])
      index <- readr::read_tsv(result$files[["index"]], show_col_types = FALSE)
      stopifnot(native$converged, identical(native$variant_id, colnames(expected$alpha)),
                max(abs(native$pip - expected$pip)) < 1e-8,
                max(abs(native$z - expected$z)) < 1e-8,
                identical(native$sets$cs, expected$sets$cs),
                index$credible_set_count == 1L, identical(summary$variant, members),
                all(summary$cs_size == length(members)),
                identical(full$variant, native$variant_id),
                identical(unname(full$pip), unname(native$pip)),
                identical(lbf$variant, native$variant_id))
      message(sprintf("Synthetic fit %s, n = %d, %d variants, top PIP %.9f, max errors %.2g (PIP) and %.2g (z)",
                      label, length(cohort), nrow(full), max(full$pip),
                      max(abs(native$pip - expected$pip)), max(abs(native$z - expected$z))))
    }
    native
  }
  run_named_test("a planted signal survives missing codes and independent sample orders", {
    shuffled <- sample(ids)
    baseline <- fit("NA", shuffled, "NA", extra)
    minus <- fit("minus", shuffled, "-1", replace(extra, is.na(extra), -1))
    stopifnot(identical(baseline, minus))
    invisible(fit("reordered", rev(shuffled), "NA", replace(extra, is.na(extra), -1)))
    empty <- extra[0, , drop = FALSE]
    no_features <- fit("empty", shuffled, "NA", empty)
    stopifnot(identical(no_features$variant_id, rownames(calls)[c(1, 4:6)]),
              identical(no_features, fit("empty-minus", shuffled, "-1", empty)))
  })
  run_named_test("two variants with identical calls share the signal in a single set", {
    pair <- rbind(extra, chr1_74_A_G = extra[causal, ])
    members <- c(causal, "chr1_74_A_G")
    expected <- direct_fit(cbind(x, chr1_74_A_G = x[, causal]))
    paired <- fit("paired", sample(ids), "-1", pair, expected, members)
    stopifnot(max(abs(paired$pip[paired$variant_id %in% members] - 0.5)) < 1e-6)
  })
}
