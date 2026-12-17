# Catch effect-specific alpha values exported as variant PIPs, including the
# loss of native PIPs for variants outside credible sets.
run_susie_output_pip_tests <- function(repo_dir = ".") {
  functions_path <- Sys.getenv("SUSIER_FUNCTIONS_PATH",
                              unset = file.path(repo_dir, "R", "utils"))
  helpers <- new.env(parent = globalenv())
  for (file in c("InitFunctions.R", "SusiePerformance.R", "SusieFunctions.R",
                 "SusieOutputFunctions.R")) {
    sys.source(file.path(functions_path, file), envir = helpers)
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  # Two correlated pairs produce two credible sets. Keep all fitted effects
  # active so their combined PIPs differ from the assigned effect's alpha.
  set.seed(20261109L)
  n <- 120L
  p <- 20L
  variant_ids <- paste0("chr1_", 1000L + seq_len(p), "_A_G")
  x <- matrix(rnorm(n * p), nrow = n,
              dimnames = list(NULL, variant_ids))
  x[, 2L] <- x[, 1L] + rnorm(n, sd = 0.1)
  x[, 4L] <- x[, 3L] + rnorm(n, sd = 0.1)
  y <- cbind(0.65 * x[, 1L] - 0.55 * x[, 3L] + rnorm(n))
  fitted <- suppressMessages(susieR::susie(
    x, y, L = 10L, estimate_prior_variance = FALSE,
    scaled_prior_variance = 0.1, compute_univariate_zscore = TRUE
  ))
  fitted$variant_id <- variant_ids
  stopifnot("The fixture must produce multiple credible sets" =
              length(fitted$sets$cs) >= 2L)
  cs_variants <- unlist(fitted$sets$cs, use.names = FALSE)
  assigned_effects <- rep(fitted$sets$cs_index, lengths(fitted$sets$cs))
  assigned_alpha <- fitted$alpha[cbind(assigned_effects, cs_variants)]
  stopifnot("The fixture must separate native PIPs from assigned alpha" =
              any(abs(fitted$pip[cs_variants] - assigned_alpha) > 0.01),
            "The fixture must retain variants outside credible sets" =
              length(setdiff(seq_len(p), cs_variants)) > 0L)

  results <- list(gene1 = fitted)
  regions <- tibble::tibble(phenotype_id = "gene1", region = "chr1_1_2000")
  tables <- helpers$formatSusieOutputs(results, regions)
  cached <- helpers$formatSusieOutputs(
    results, regions, extracted_results = list(gene1 = helpers$extractResults(fitted))
  )

  # Use the native fit as the oracle. Do not recalculate PIPs from alpha or
  # credible-set membership in the test.
  failures <- character()
  check <- function(condition, label) {
    if (!isTRUE(condition)) failures <<- c(failures, label)
  }
  same_pips <- function(table) {
    index <- match(table$variant, fitted$variant_id)
    !anyNA(index) && !anyNA(table$pip) &&
      isTRUE(all.equal(unname(table$pip), unname(fitted$pip[index]),
                       tolerance = 0, check.attributes = FALSE))
  }
  check(nrow(tables$in_cs_variant_df) > 0L && same_pips(tables$in_cs_variant_df),
        "Credible-set output PIPs must equal native fitted PIPs, not assigned alpha")
  check(nrow(tables$variant_df) == p &&
          !anyDuplicated(tables$variant_df$variant) &&
          setequal(tables$variant_df$variant, variant_ids),
        "Full output must contain each fitted variant exactly once")
  check(same_pips(tables$variant_df),
        "Full output PIPs must equal native fitted PIPs for every variant")
  outside_cs <- tables$variant_df %>%
    dplyr::filter(is.na(cs_index))
  check(nrow(outside_cs) > 0L && same_pips(outside_cs),
        "Variants outside credible sets must retain native PIPs instead of NA")
  check(identical(tables, cached),
        "Cached extractions must preserve the complete PIP outputs")
  output_dir <- tempfile("susier-native-pip-output-")
  dir.create(output_dir)
  on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)
  files <- helpers$writeSusieOutputs(results, tables, file.path(output_dir, "gene1"))
  check(same_pips(arrow::read_parquet(files[["summary"]])),
        "Serialized credible-set output must preserve native PIPs")
  check(same_pips(arrow::read_parquet(files[["full"]])),
        "Serialized full output must preserve every native PIP")
  if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)

  # SuSiE caps L at the predictor count. The export still has ten effect slots.
  set.seed(22L)
  genotypes <- matrix(as.double(rbinom(n * 12L, 2L, 0.25)), nrow = n,
                      dimnames = list(NULL, variant_ids[1:12]))
  trait <- cbind(genotypes[, 1L] + rnorm(n, sd = 0.6))
  fit_window <- function(width, outcome) {
    predictors <- genotypes[, seq_len(width), drop = FALSE]
    fit <- suppressMessages(susieR::susie(
      predictors, outcome, L = 10L, scaled_prior_variance = 0.1,
      compute_univariate_zscore = TRUE
    ))
    fit$variant_id <- colnames(predictors)
    fit
  }
  purrr::walk(1:10, function(width) {
    fit <- fit_window(width, trait)
    extracted <- helpers$extractResults(fit)
    stopifnot(fit$converged, identical(fit$sets$cs$L1, 1L),
              identical(extracted$cs_df$cs_id, names(fit$sets$cs)))
    results <- list(gene1 = fit)
    small <- helpers$formatSusieOutputs(
      results, regions, extracted_results = list(gene1 = extracted)
    )
    files <- helpers$writeSusieOutputs(
      results, small, file.path(output_dir, paste0("width_", width))
    )
    saved <- readRDS(files[["rds"]])$gene1
    summary <- arrow::read_parquet(files[["summary"]])
    full <- arrow::read_parquet(files[["full"]])
    lbf <- arrow::read_parquet(files[["lbf"]])
    stopifnot(identical(saved$sets$cs, fit$sets$cs),
              identical(saved$alpha, fit$alpha),
              identical(summary$cs_index, names(saved$sets$cs)),
              identical(summary$variant, saved$variant_id[saved$sets$cs$L1]),
              identical(unname(summary$pip), unname(fit$pip[1L])),
              identical(full$variant, fit$variant_id),
              identical(unname(full$pip), unname(fit$pip)),
              identical(lbf$variant, fit$variant_id),
              identical(names(full), names(tables$variant_df)),
              identical(names(lbf), names(tables$lbf_df)))
    check_effects <- function(table, prefix, native) {
      expected <- matrix(NA_real_, nrow = width, ncol = 10L)
      expected[, seq_len(nrow(native))] <- t(native)
      actual <- table[paste0(prefix, 1:10)]
      stopifnot(all(purrr::map_lgl(actual, is.double)),
                identical(unname(as.matrix(actual)), expected))
    }
    check_effects(full, "alpha", fit$alpha)
    check_effects(full, "mu_", fit$mu)
    check_effects(full, "mu2_", fit$mu2)
    check_effects(lbf, "lbf_variable", fit$lbf_variable)
  })
  null_fit <- fit_window(4L, cbind(rnorm(n)))
  empty <- helpers$formatSusieOutputs(list(gene1 = null_fit), regions)
  stopifnot(!length(null_fit$sets$cs), !nrow(empty$cs_df),
            !nrow(empty$in_cs_variant_df), !nrow(empty$variant_df), !nrow(empty$lbf_df))

  # Two physical PGEN records can have the same position and alleles.
  colnames(genotypes)[2L] <- colnames(genotypes)[1L]
  check_repeated_labels <- function(members) {
    fit <- fit_window(4L, trait)
    output <- helpers$formatSusieOutputs(list(gene1 = fit), regions)
    stopifnot(identical(fit$sets$cs$L1, members),
              identical(output$variant_df$variant, fit$variant_id),
              identical(output$lbf_df$variant, fit$variant_id),
              identical(which(output$variant_df$cs_index == "L1"), members),
              identical(unname(output$variant_df$pip), unname(fit$pip)),
              identical(unname(output$in_cs_variant_df$pip), unname(fit$pip[members])))
  }
  check_repeated_labels(1L)

  # Only the second copy is explained by a covariate. It is column 3 of
  # the reusable matrix and column 2 of the selected window.
  merged <- genotypes[, c(5L, 1:4)]
  adjustment <- helpers$createCovariateAdjustment(cbind(1, merged[, 3L]))
  adjusted <- helpers$residualizeWithCovariates(
    adjustment, merged, variant_ids = colnames(merged)
  )
  diagnostics <- adjustment$state$covariate_explained_variants
  stopifnot(identical(diagnostics$variant_id, colnames(merged)[3L]),
            identical(diagnostics$residual_sd_ratio,
                      diagnostics$residual_sd / diagnostics$input_scale))
  keep <- c(FALSE, rep(TRUE, 4L))
  window <- adjusted[, keep, drop = FALSE]
  local_diagnostics <- helpers$subsetCovariateDiagnostics(
    diagnostics, keep, colnames(window)
  )
  guarded <- suppressMessages(helpers$fitSusieModel(
    window, helpers$residualizeWithCovariates(adjustment, trait),
    legacy = TRUE, covariate_explained_variants = local_diagnostics
  ))
  guarded$variant_id <- colnames(window)
  stopifnot(identical(guarded$sets$cs$L1, 1L))
  guarded_tables <- helpers$formatSusieOutputs(list(gene1 = guarded), regions)
  stopifnot(identical(guarded_tables$cs_df$has_covariate_explained_variant, FALSE),
            identical(names(guarded_tables$covariate_explained_variants),
                      names(tables$covariate_explained_variants)))
  files <- helpers$writeSusieOutputs(list(gene1 = guarded), guarded_tables,
                                     file.path(output_dir, "guarded"))
  guarded <- readRDS(files[["rds"]])$gene1
  stopifnot(identical(helpers$extractResults(guarded)$cs_df$has_covariate_explained_variant,
                      FALSE))
  # Legacy fits only have labels. Warn before applying the old flag to both.
  old_fit <- guarded
  attr(old_fit$covariate_explained_variants, "predictor_index") <- NULL
  warned <- FALSE
  old_result <- withCallingHandlers(helpers$extractResults(old_fit), warning = function(w) {
    if (grepl("without predictor indices", conditionMessage(w), fixed = TRUE)) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
  stopifnot(warned, identical(old_result$cs_df$has_covariate_explained_variant, TRUE))
  # Move membership to the explained predictor to test the positive flag.
  guarded$sets$cs$L1 <- 2L
  stopifnot(identical(helpers$extractResults(guarded)$cs_df$has_covariate_explained_variant,
                      TRUE))

  genotypes[, 2L] <- genotypes[, 1L]
  check_repeated_labels(1:2)

  message("SuSiE output tests passed for native PIPs, cached output, small windows and repeated labels")
  invisible(TRUE)
}
