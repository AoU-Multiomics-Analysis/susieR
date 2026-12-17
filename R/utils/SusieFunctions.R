# Core SuSiE fine-mapping helpers used by susie.R and the CV workflow.

# Use the same filter decision for batch preparation, provenance and model fits.
requiresAncestryMaf <- function(MAF_threshold, ancestry_df, variant_list) {
  if (!is.numeric(MAF_threshold) || length(MAF_threshold) != 1L ||
      !is.finite(MAF_threshold) || MAF_threshold < 0 || MAF_threshold > 0.5) {
    stop("MAF must be one number from 0 to 0.5", call. = FALSE)
  }
  if (!is.null(variant_list) || MAF_threshold == 0) return(FALSE)
  if (is.null(ancestry_df)) {
    stop("A positive MAF requires Ancestry unless VariantList is supplied", call. = FALSE)
  }
  TRUE
}

# Filter variants by per-ancestry MAF or by an explicit variant allowlist.
filterMAF <- function(genotype_matrix,
                      ancestry_df = NULL,
                      MAF_threshold = 0,
                      variant_list = NULL) {
  if (requiresAncestryMaf(MAF_threshold, ancestry_df, variant_list)) {
    message("Filtering genotype matrix by ancestry MAF")
    ancestry_ids <- as.character(ancestry_df$research_id)
    .validatePgenSampleIds(ancestry_ids, "Ancestry sample IDs")
    groups <- ancestry_df$ancestry_pred_other[match(colnames(genotype_matrix), ancestry_ids)]
    eligible <- which(!is.na(groups) & groups != "oth")
    if (!length(eligible)) stop("No genotype samples have an eligible ancestry", call. = FALSE)
    # Process each ancestry by row position. Labels can repeat in a PGEN file.
    keep <- rep(FALSE, nrow(genotype_matrix))
    for (samples in split(eligible, groups[eligible], drop = TRUE)) {
      calls <- genotype_matrix[, samples, drop = FALSE]
      calls[calls == -1] <- NA_real_
      frequency <- rowMeans(calls, na.rm = TRUE) / 2
      maf <- pmin(frequency, 1 - frequency)
      keep <- keep | (!is.na(maf) & maf > MAF_threshold)
    }
    return(genotype_matrix[keep, , drop = FALSE])
  }
  if (!is.null(variant_list)) {
    message("Filtering genotype matrix by external variant set")
    requested <- ImportVariantList(variant_list)
    rownames(genotype_matrix) <- stringr::str_replace(rownames(genotype_matrix), "^chrchr", "chr")
    return(genotype_matrix[rownames(genotype_matrix) %in% requested, , drop = FALSE])
  }
  message("No variant filtering parameters supplied")
  genotype_matrix
}

# Ignore missing calls before counting observed ALT alleles in the fit cohort.
filterObservedGenotypes <- function(mat, imputed = FALSE, additional_rows = 0L) {
  if (!is.matrix(mat) || !is.numeric(mat)) {
    stop("Genotypes must be a numeric matrix", call. = FALSE)
  }
  if (!imputed) mat[mat == -1] <- NA_real_
  keep <- rowSums(round(mat), na.rm = TRUE) != 0
  # Generic additional features can be signed or fractional. A zero sum
  # does not imply that every observed value was zero.
  if (additional_rows > 0L) {
    extra <- nrow(mat) - additional_rows + seq_len(additional_rows)
    keep[extra] <- rowSums(mat[extra, , drop = FALSE] != 0, na.rm = TRUE) > 0
  }
  if (!any(keep)) stop("No variant with alt alleles", call. = FALSE)
  mat[keep, , drop = FALSE]
}

# Impute missing values (sentinel -1 or NA) with row means.
impute_matrix_rowmean <- function(mat, missing_value = -1) {
  # mat: numeric matrix (variants x samples)
  # Replace sentinel with NA
  mat[mat == missing_value] <- NA_real_
  rmv <- rowMeans(mat, na.rm = TRUE)
  # If a row is all NA, set to 0
  rmv[is.na(rmv)] <- 0
  # Fill NAs by broadcasting row means
  inds_na <- which(is.na(mat), arr.ind = TRUE)
  if (nrow(inds_na) > 0) {
    mat[inds_na] <- rmv[inds_na[,1]]
  }
  mat
}

# Standardize variants by subtracting row means without large transposes.
standardize_rows <- function(mat) {
  rm <- rowMeans(mat)
  # subtract row means (in-place-like by using sweep)
  mat <- mat - rm
  # return (variants x samples) standardized matrix
  mat
}

# Record frequency from complete, uncentered diploid ALT dosages. Generic
# additional features outside this encoding have unknown allele frequency.
cohortMafFromDosages <- function(mat) {
  if (!nrow(mat)) return(numeric())
  frequency <- rowMeans(mat) / 2
  ranges <- matrixStats::rowRanges(mat)
  maf <- pmin(frequency, 1 - frequency)
  known <- is.finite(ranges[, 1L]) & is.finite(ranges[, 2L]) &
    ranges[, 1L] >= 0 & ranges[, 2L] <= 2 & is.finite(maf)
  maf[!known] <- NA_real_
  unname(as.double(maf))
}

normalize_chr <- function(chr) {
  stringr::str_remove(as.character(chr), "^(?i:chr)+")
}

parse_variant_ids <- function(variant_ids) {
  parts <- stringr::str_split_fixed(variant_ids, "_", 4)
  data.frame(
    variant_id = variant_ids,
    chromosome = normalize_chr(parts[, 1]),
    position = suppressWarnings(as.integer(parts[, 2])),
    stringsAsFactors = FALSE
  )
}

writeVariantPositionSummary <- function(summary_df, output_file) {
  if (is.null(output_file)) {
    return(invisible(NULL))
  }

  write_header <- !file.exists(output_file)
  quoted_columns <- which(vapply(summary_df, function(column) {
    is.character(column) && any(grepl('["\t\r\n]', column), na.rm = TRUE)
  }, logical(1)))
  utils::write.table(
    summary_df,
    file = output_file,
    sep = "\t",
    quote = if (length(quoted_columns)) quoted_columns else FALSE,
    qmethod = "double",
    row.names = FALSE,
    col.names = write_header,
    append = !write_header
  )
  invisible(NULL)
}

reportVariantDirectionCounts <- function(variant_ids,
                                         feature_meta,
                                         context = "genotype matrix",
                                         output_file = NULL,
                                         requested_window_start = NA_real_,
                                         requested_window_end = NA_real_) {
  variant_info <- parse_variant_ids(variant_ids)
  feature_meta <- feature_meta[seq_len(min(nrow(feature_meta), 1)), , drop = FALSE]

  if (nrow(feature_meta) == 0) {
    message("Variant position summary skipped: no feature metadata available")
    return(invisible(NULL))
  }

  feature_chr <- normalize_chr(feature_meta$chromosome[[1]])
  feature_pos <- suppressWarnings(as.numeric(feature_meta$phenotype_pos[[1]]))
  feature_id <- feature_meta$phenotype_id[[1]]

  if (is.na(feature_pos)) {
    message(
      "Variant position summary skipped for ",
      feature_id,
      ": feature position is missing or non-numeric"
    )
    return(invisible(NULL))
  }

  same_chr <- variant_info$chromosome == feature_chr & !is.na(variant_info$position)
  signed_distances <- variant_info$position[same_chr] - feature_pos
  abs_distances <- abs(signed_distances)
  upstream_count <- sum(same_chr & variant_info$position < feature_pos)
  downstream_count <- sum(same_chr & variant_info$position > feature_pos)
  at_feature_count <- sum(same_chr & variant_info$position == feature_pos)
  uncounted_count <- sum(!same_chr | is.na(variant_info$position))
  min_signed_distance <- if (length(signed_distances) > 0) min(signed_distances) else NA_real_
  max_signed_distance <- if (length(signed_distances) > 0) max(signed_distances) else NA_real_
  min_abs_distance <- if (length(abs_distances) > 0) min(abs_distances) else NA_real_
  max_abs_distance <- if (length(abs_distances) > 0) max(abs_distances) else NA_real_
  requested_window_size <- if (
    !is.na(requested_window_start) &&
      !is.na(requested_window_end)
  ) {
    requested_window_end - requested_window_start + 1
  } else {
    NA_real_
  }
  summary_df <- data.frame(
    phenotype_id = feature_id,
    context = context,
    feature_chromosome = feature_chr,
    feature_position = feature_pos,
    requested_window_start = requested_window_start,
    requested_window_end = requested_window_end,
    requested_window_size_bp = requested_window_size,
    total_variants_tested = length(variant_ids),
    same_chromosome_parseable_variants = sum(same_chr),
    upstream_variants = upstream_count,
    downstream_variants = downstream_count,
    variants_at_feature_coordinate = at_feature_count,
    uncounted_variants = uncounted_count,
    min_abs_distance_bp = min_abs_distance,
    max_abs_distance_bp = max_abs_distance,
    min_signed_distance_bp = min_signed_distance,
    max_signed_distance_bp = max_signed_distance,
    stringsAsFactors = FALSE
  )

  message(
    "Variant position summary for ",
    feature_id,
    " at ",
    feature_chr,
    ":",
    feature_pos,
    " after loading ",
    context,
    ": ",
    length(variant_ids),
    " total variants tested, ",
    upstream_count,
    " upstream, ",
    downstream_count,
    " downstream, ",
    at_feature_count,
    " at the feature coordinate, ",
    uncounted_count,
    " uncounted due to chromosome mismatch or unparsable position, ",
    "min abs distance ",
    min_abs_distance,
    " bp, max abs distance ",
    max_abs_distance,
    " bp, requested window ",
    requested_window_start,
    "-",
    requested_window_end,
    " (",
    requested_window_size,
    " bp)"
  )
  writeVariantPositionSummary(summary_df, output_file)
  invisible(NULL)
}

merge_phenotype_windows <- function(phenotype_meta, phenotype_ids, cis_distance) {
  windows <- phenotype_meta %>%
    dplyr::filter(phenotype_id %in% phenotype_ids) %>%
    dplyr::transmute(
      chromosome = as.character(chromosome),
      chromosome_norm = normalize_chr(chromosome),
      start = pmax(1, as.numeric(phenotype_pos) - cis_distance),
      end = as.numeric(phenotype_pos) + cis_distance
    ) %>%
    dplyr::arrange(chromosome_norm, start, end)

  if (nrow(windows) == 0) {
    return(windows)
  }

  merged <- list()
  current <- windows[1, , drop = FALSE]
  for (i in seq_len(nrow(windows))[-1]) {
    row <- windows[i, , drop = FALSE]
    if (row$chromosome_norm == current$chromosome_norm && row$start <= current$end) {
      current$end <- max(current$end, row$end)
    } else {
      merged[[length(merged) + 1]] <- current
      current <- row
    }
  }
  merged[[length(merged) + 1]] <- current
  dplyr::bind_rows(merged)
}

# Store the small covariate factor instead of a sample-by-sample matrix.
emptyCovariateExplainedVariants <- function() {
  tibble::tibble(variant_id = character(), input_scale = double(),
                 residual_sd = double(), residual_sd_ratio = double())
}

createCovariateAdjustment <- function(covariates_matrix) {
  state <- new.env(parent = emptyenv())
  state$hat <- NULL
  state$legacy_cache <- NULL
  state$covariate_explained_variants <- emptyCovariateExplainedVariants()
  list(
    covariates = covariates_matrix,
    projection = covariates_matrix %*% solve(crossprod(covariates_matrix)),
    state = state
  )
}

# Inputs must already follow the covariate sample order, as in the dense path.
residualizeWithCovariates <- function(adjustment, values, force_dense = FALSE,
                                      variant_ids = NULL) {
  dense <- force_dense || !is.null(adjustment$state$hat)
  if (dense) {
    if (is.null(adjustment$state$hat)) {
      adjustment$state$hat <- diag(nrow(adjustment$covariates)) -
        adjustment$projection %*% t(adjustment$covariates)
    }
    residuals <- adjustment$state$hat %*% values
    if (is.null(variant_ids)) return(residuals)
  } else {
    residuals <- values - adjustment$projection %*% crossprod(adjustment$covariates, values)
  }
  # SuSiE can amplify rounding errors when it scales an almost fully
  # explained column. Compare column scales without a full squared matrix.
  input_matrix <- if (is.null(dim(values))) matrix(values, ncol = 1L) else values
  input_scale <- pmax(matrixStats::colSds(input_matrix), abs(colMeans(input_matrix)))
  residual_sd <- matrixStats::colSds(residuals)
  if (!dense && any(input_scale > 0 & residual_sd <= 1e-8 * input_scale, na.rm = TRUE)) {
    # Keep the original multiplication dimensions and operation order for the
    # complete input. A column subset can use different BLAS accumulation.
    adjustment$state$hat <- diag(nrow(adjustment$covariates)) -
      adjustment$projection %*% t(adjustment$covariates)
    residuals <- adjustment$state$hat %*% values
    if (!is.null(variant_ids)) residual_sd <- matrixStats::colSds(residuals)
  }
  if (!is.null(variant_ids)) {
    if (length(variant_ids) != ncol(residuals)) {
      stop("Variant IDs must match the genotype columns")
    }
    flagged <- which(input_scale > 0 & residual_sd <= 1e-8 * input_scale)
    diagnostics <- tibble::tibble(
      variant_id = as.character(variant_ids[flagged]),
      input_scale = unname(input_scale[flagged]),
      residual_sd = unname(residual_sd[flagged]),
      residual_sd_ratio = residual_sd / input_scale
    )
    # Retain the physical column only when a flagged label is ambiguous.
    # The diagnostic table keeps its four public columns.
    if (length(flagged) && any(diagnostics$variant_id %in% variant_ids[duplicated(variant_ids)])) {
      attr(diagnostics, "predictor_index") <- unname(flagged)
    }
    adjustment$state$covariate_explained_variants <- diagnostics
  }
  residuals
}

# Convert indices in a reusable genotype matrix to indices in this window.
subsetCovariateDiagnostics <- function(diagnostics, variant_idx, variant_names) {
  indices <- attr(diagnostics, "predictor_index", exact = TRUE)
  if (is.null(indices)) {
    return(dplyr::filter(diagnostics, .data$variant_id %in% .env$variant_names))
  }
  local <- match(indices, which(variant_idx))
  keep <- !is.na(local)
  selected <- diagnostics[keep, , drop = FALSE]
  ambiguous <- any(keep) && any(selected$variant_id %in% variant_names[duplicated(variant_names)])
  attr(selected, "predictor_index") <- if (ambiguous) local[keep]
  selected
}

# eQTLUtils infers numbers from the Tabix header. Restore the literal sample
# IDs in file order before ancestry matching or selection of fit samples.
readDosageWindow <- function(chr, start, end, dosage_file) {
  header <- scan(dosage_file, what = character(), nlines = 1L, sep = "\t",
                 na.strings = character(), quote = "", quiet = TRUE)
  samples <- header[-(1:4)]
  .validatePgenSampleIds(samples, "Dosage sample IDs")
  calls <- eQTLUtils::extractGenotypeMatrixFromDosage(
    chr = chr, start = start, end = end, dosage_file = dosage_file
  )
  if (ncol(calls) != length(samples)) {
    stop("Dosage sample IDs do not match the genotype matrix width", call. = FALSE)
  }
  colnames(calls) <- samples
  calls
}

prepareReusableGenotype <- function(phenotype_ids,
                                    se,
                                    genotype_file,
                                    covariates,
                                    cis_distance,
                                    ancestry_data = NULL,
                                    MAF = 0,
                                    variant_list = NULL,
                                    additional_genotypes = NULL,
                                    force_dense = FALSE) {
  phenotype_ids <- unname(unlist(phenotype_ids))
  if (!is.character(genotype_file)) {
    message("Reusable genotype matrix requested but genotype input is already pre-loaded; using per-phenotype path")
    return(NULL)
  }
  if (!is.null(additional_genotypes)) {
    message("Reusable genotype matrix requested but additional genotypes are present; using per-phenotype path")
    return(NULL)
  }

  phenotype_meta <- SummarizedExperiment::rowData(se) %>% as.data.frame()
  merged_windows <- merge_phenotype_windows(phenotype_meta, phenotype_ids, cis_distance)
  if (nrow(merged_windows) != 1) {
    message(
      "Reusable genotype matrix requested, but selected phenotype windows merged into ",
      nrow(merged_windows),
      " regions; using per-phenotype path"
    )
    return(NULL)
  }

  message(
    "Preparing reusable genotype matrix for ",
    merged_windows$chromosome,
    ":",
    merged_windows$start,
    "-",
    merged_windows$end
  )
  first_phenotype <- phenotype_ids[[1]]
  gene_vector <- eQTLUtils::extractPhentypeFromSE(first_phenotype, se, "counts")
  sample_ids <- as.character(gene_vector$genotype_id)
  .validatePgenSampleIds(sample_ids, "Phenotype genotype IDs")
  covariates_matrix <- cbind(covariates[sample_ids, , drop = FALSE], 1)
  adjustment <- createCovariateAdjustment(covariates_matrix)

  genotype_matrix <- readDosageWindow(
    chr = merged_windows$chromosome,
    start = merged_windows$start,
    end = merged_windows$end,
    dosage_file = genotype_file
  ) %>%
    filterMAF(ancestry_data, MAF_threshold = MAF, variant_list = variant_list)

  message("Subsetting reusable genotype matrix to individuals in the molecular data")
  gt_matrix <- genotype_matrix[, sample_ids, drop = FALSE]
  rm(genotype_matrix)
  gc()

  gt_matrix <- filterObservedGenotypes(gt_matrix)
  gt_matrix <- impute_matrix_rowmean(gt_matrix, missing_value = -1)
  variant_names <- rownames(gt_matrix)
  cohort_maf <- cohortMafFromDosages(gt_matrix)

  message("Standardizing reusable genotype matrix")
  gt_std <- standardize_rows(gt_matrix)
  rm(gt_matrix)
  gc()

  message("Computing reusable gt_hat")
  gt_hat <- residualizeWithCovariates(adjustment, t(gt_std), force_dense = force_dense,
                                     variant_ids = variant_names)
  rm(gt_std)
  gc()

  list(
    gt_hat = gt_hat,
    variant_names = variant_names,
    cohort_maf = cohort_maf,
    variant_info = parse_variant_ids(variant_names),
    sample_ids = sample_ids,
    covariate_adjustment = adjustment,
    dense = !is.null(adjustment$state$hat),
    covariate_explained_variants = adjustment$state$covariate_explained_variants,
    phenotype_ids = phenotype_ids
  )
}

# Keep literal sample IDs. Even a gene with no additional rows uses the
# sample columns of the additional file to restrict the cohort.
MergeAdditionalGenotypes <- function(GenotypeMatrix, AdditionalGenotypes) {
  .validatePgenSampleIds(colnames(GenotypeMatrix), "Genotype sample IDs")
  .validatePgenSampleIds(colnames(AdditionalGenotypes), "Additional genotype sample IDs")
  common <- intersect(colnames(GenotypeMatrix), colnames(AdditionalGenotypes))
  if (!length(common)) {
    stop("No overlapping samples between GenotypeMatrix and AdditionalGenotypes")
  }
  rbind(GenotypeMatrix[, common, drop = FALSE], AdditionalGenotypes[, common, drop = FALSE])
}

# Keep the original model settings and calculate marginal scores after fitting.
fitSusieModel <- function(X, y, legacy = FALSE,
                          covariate_explained_variants = emptyCovariateExplainedVariants()) {
  message("Fitting SuSiE model")
  postprocess <- if (legacy) NULL else function(fitted, stats) {
    message("Calculating marginal z-scores")
    fitted$z <- computeMarginalZScores(X, y, .x_stats = stats)
    fitted
  }
  fitted <- runSusieWithFitOptimizations(X, y,
                        L = 10,
                        estimate_residual_variance = TRUE,
                        estimate_prior_variance = TRUE,
                        scaled_prior_variance = 0.1,
                        verbose = TRUE,
                        compute_univariate_zscore = legacy,
                        min_abs_corr = 0.5,
                        .postprocess = postprocess)
  fitted$covariate_explained_variants <- covariate_explained_variants
  fitted$phenotype_residual_SD <- stats::sd(drop(y))
  fitted
}

# Fine-map one phenotype by loading local cis dosages, residualizing expression
# and genotypes against covariates, then fitting susieR.
finemapPhenotype <- function(phenotype_id, se, genotype_file, covariates, cis_distance,ancestry_data = NULL,MAF = 0,variant_list = NULL,additional_genotypes = NULL,reusable_genotype = NULL,variant_report_file = NULL,timing_callback = NULL,genotype_imputer = NULL,genotypes_imputed = FALSE){
  if (!is.null(timing_callback) && !is.function(timing_callback)) {
    stop("timing_callback must be a function or NULL", call. = FALSE)
  }
  timing_event <- function(stage, event) {
    if (!is.null(timing_callback)) timing_callback(stage, event)
    invisible(NULL)
  }
  timing_stage <- "data_preparation"
  timing_event(timing_stage, "start")
  on.exit({
    if (!is.null(timing_stage)) timing_event(timing_stage, "failed")
  }, add = TRUE)
  timed_fit <- function(...) {
    timing_event("data_preparation", "complete")
    timing_stage <<- "fine_mapping"
    timing_event(timing_stage, "start")
    fitted <- fitSusieModel(...)
    timing_event(timing_stage, "complete")
    timing_stage <<- NULL
    fitted
  }
  message("Processing phenotype: ", phenotype_id)
  
  # Extract and rank-normalize the target phenotype from the SummarizedExperiment.
  gene_vector = eQTLUtils::extractPhentypeFromSE(phenotype_id, se, "counts") %>%
    dplyr::mutate(phenotype_value_std = qnorm((rank(phenotype_value, na.last = "keep") - 0.5) / sum(!is.na(phenotype_value))))
  selected_phenotype = phenotype_id
  gene_meta = dplyr::filter(SummarizedExperiment::rowData(se) %>% as.data.frame(), phenotype_id == selected_phenotype)

  if (!is.null(reusable_genotype)) {
    message("Using reusable residualized genotype matrix")
    cache_state <- reusable_genotype$covariate_adjustment$state
    if (!is.null(cache_state$legacy_cache)) {
      reusable_genotype <- cache_state$legacy_cache
    }
    sample_ids <- reusable_genotype$sample_ids
    gene_vector <- gene_vector %>%
      dplyr::filter(genotype_id %in% sample_ids)
    sample_match <- match(sample_ids, gene_vector$genotype_id)
    if (any(is.na(sample_match))) {
      stop("Reusable genotype matrix sample set does not match phenotype samples")
    }
    gene_vector <- gene_vector[sample_match, , drop = FALSE]
    expression_vector <- residualizeWithCovariates(reusable_genotype$covariate_adjustment,
                                                  gene_vector$phenotype_value_std)
    if (!reusable_genotype$dense &&
        !is.null(reusable_genotype$covariate_adjustment$state$hat)) {
      # A later response can require legacy arithmetic after a fast genotype
      # cache was made. Rebuild the same full merged window, then subset it.
      message("Rebuilding the reusable genotype matrix with the legacy covariate adjustment")
      legacy_cache <- prepareReusableGenotype(
        reusable_genotype$phenotype_ids, se, genotype_file, covariates,
        cis_distance, ancestry_data = ancestry_data, MAF = MAF,
        variant_list = variant_list, additional_genotypes = additional_genotypes,
        force_dense = TRUE
      )
      if (!identical(legacy_cache$sample_ids, reusable_genotype$sample_ids) ||
          !identical(legacy_cache$variant_names, reusable_genotype$variant_names)) {
        stop("Legacy reusable genotype rebuild changed the sample or variant order")
      }
      cache_state$legacy_cache <- legacy_cache
      cache_state$hat <- NULL
      reusable_genotype <- legacy_cache
      expression_vector <- residualizeWithCovariates(reusable_genotype$covariate_adjustment,
                                                    gene_vector$phenotype_value_std)
    }
    names(expression_vector) <- sample_ids

    phenotype_chr <- normalize_chr(gene_meta$chromosome)
    phenotype_start <- gene_meta$phenotype_pos - cis_distance
    phenotype_end <- gene_meta$phenotype_pos + cis_distance
    variant_idx <- reusable_genotype$variant_info$chromosome == phenotype_chr &
      reusable_genotype$variant_info$position >= phenotype_start &
      reusable_genotype$variant_info$position <= phenotype_end
    variant_idx[is.na(variant_idx)] <- FALSE
    if (!any(variant_idx, na.rm = TRUE)) {
      message(
        "Reusable genotype matrix has no variants overlapping ",
        phenotype_chr,
        ":",
        phenotype_start,
        "-",
        phenotype_end,
        "; using per-phenotype genotype extraction"
      )
      message(
        "Reusable genotype chromosomes: ",
        paste(utils::head(unique(reusable_genotype$variant_info$chromosome), 10), collapse = ", ")
      )
    } else {
      gt_hat <- reusable_genotype$gt_hat[, variant_idx, drop = FALSE]
      variant_names <- reusable_genotype$variant_names[variant_idx]
      reportVariantDirectionCounts(
        variant_names,
        gene_meta,
        context = "reusable genotype matrix subset",
        output_file = variant_report_file,
        requested_window_start = phenotype_start,
        requested_window_end = phenotype_end
      )
      explained_variants <- subsetCovariateDiagnostics(
        reusable_genotype$covariate_explained_variants, variant_idx, variant_names
      )
      fitted <- timed_fit(gt_hat, expression_vector, legacy = reusable_genotype$dense,
                              covariate_explained_variants = explained_variants)
      fitted$variant_id = variant_names
      fitted$cohort_maf <- reusable_genotype$cohort_maf[variant_idx]
      return(fitted)
    }
  }

  phenotype_start <- gene_meta$phenotype_pos - cis_distance
  phenotype_end <- gene_meta$phenotype_pos + cis_distance
  if (is.character(genotype_file)) {
    message("Loading genotype matrix")
    genotype_matrix <- readDosageWindow(
      chr = gene_meta$chromosome, start = phenotype_start, end = phenotype_end,
      dosage_file = genotype_file
    ) %>%
      filterMAF(ancestry_data, MAF_threshold = MAF, variant_list = variant_list)
  } else {
    message("Using pre-loaded genotype matrix")
    genotype_matrix <- genotype_file
  }

  # Rank normalization uses the original phenotype cohort. Fit both
  # regressions on the same retained individuals in phenotype order.
  if (!is.null(additional_genotypes)) {
    message("Merging with additional genotypes")
    genotype_matrix <- MergeAdditionalGenotypes(genotype_matrix, additional_genotypes)
    gene_vector <- dplyr::filter(gene_vector, genotype_id %in% colnames(genotype_matrix))
    if (!nrow(gene_vector)) stop("No overlapping genotype and phenotype samples")
  }
  sample_ids <- as.character(gene_vector$genotype_id)
  .validatePgenSampleIds(sample_ids, "Phenotype genotype IDs")
  message("Subsetting genotype matrix to ", length(sample_ids), " phenotype samples")
  gt_matrix <- genotype_matrix[, sample_ids, drop = FALSE]
  rm(genotype_matrix)
  covariates_matrix <- cbind(covariates[sample_ids, , drop = FALSE], 1)
  if (!identical(colnames(gt_matrix), sample_ids) ||
      !identical(rownames(covariates_matrix), sample_ids)) {
    stop("Genotypes and covariates must match the phenotype sample IDs", call. = FALSE)
  }
  message("Residualizing gene expression")
  adjustment <- createCovariateAdjustment(covariates_matrix)
  expression_values <- gene_vector$phenotype_value_std
  expression_vector <- residualizeWithCovariates(adjustment, expression_values)
  names(expression_vector) <- sample_ids
  gc()
  gt_matrix <- filterObservedGenotypes(gt_matrix, imputed = genotypes_imputed,
    additional_rows = if (is.null(additional_genotypes)) 0L else nrow(additional_genotypes))
  if (isTRUE(getOption("susier.memory_debug", FALSE))) {
    message("DEBUG: before imputation (local objects and sizes):")
    debug_list_locals(environment(), top_n = 100)
    debug_print_specific(environment(), var_names = c("gt_matrix", "covariates_matrix"))
    message("GC before imputation:")
    print(gc())
  }
  # Impute missing values using row means and keep variant IDs before matrix
  # operations drop or reorder row names.
  if (!genotypes_imputed) {
    gt_matrix <- if (is.null(genotype_imputer)) {
      impute_matrix_rowmean(gt_matrix, missing_value = -1)
    } else {
      genotype_imputer(gt_matrix, missing_value = -1)
    }
  }
  if (!nrow(gt_matrix)) {
    stop("No variant with alt alleles")
  }
  variant_names <- rownames(gt_matrix)
  cohort_maf <- cohortMafFromDosages(gt_matrix)
  reportVariantDirectionCounts(
    variant_names,
    gene_meta,
    context = "fine-mapping genotype matrix",
    output_file = variant_report_file,
    requested_window_start = phenotype_start,
    requested_window_end = phenotype_end
  )
  # Standardize genotypes (subtract row means)

  message('Standardizing genotypes')
  gt_std <- standardize_rows(gt_matrix)   # still variants x samples
  rm(gt_matrix)
  gc()
  # The fit uses samples by variants; apply the small factor in that orientation.
  if (isTRUE(getOption("susier.memory_debug", FALSE))) {
    message("DEBUG: before computing gt_hat (local objects and sizes):")
    debug_list_locals(environment(), top_n = 100)
    debug_print_specific(environment(), var_names = c("gt_std", "covariates_matrix", "adjustment"))
    # Estimate memory needed for gt_hat if gt_std exists
    if (exists("gt_std", envir = environment()) && !is.null(dim(get("gt_std", envir = environment())))) {
      p <- dim(get("gt_std", envir = environment()))[1]   # variants
      n <- dim(get("gt_std", envir = environment()))[2]   # samples
      est_bytes <- as.numeric(n) * as.numeric(p) * 8
      message(sprintf("Estimated gt_hat memory: %s bytes (%.2f MB)", format(est_bytes, big.mark = ","), est_bytes / 1024^2))
    }
    message("GC before gt_hat:")
    print(gc())
  }
  message('Computing gt_hat')
  gt_hat <- residualizeWithCovariates(adjustment, t(gt_std), variant_ids = variant_names)
  legacy <- !is.null(adjustment$state$hat)
  if (legacy) {
    # Genotypes can trigger the guard after the response was residualized.
    # Repeat the response with the same original dense matrix in that case.
    expression_names <- names(expression_vector)
    expression_vector <- residualizeWithCovariates(adjustment, expression_values)
    names(expression_vector) <- expression_names
  }
  explained_variants <- adjustment$state$covariate_explained_variants
  rm(gt_std)
  rm(adjustment)
  gc()


  # Fit the SuSiE model on residualized genotypes and expression.
  fitted <- timed_fit(gt_hat, expression_vector, legacy = legacy,
                          covariate_explained_variants = explained_variants)
  fitted$variant_id = variant_names
  fitted$cohort_maf <- cohort_maf
  return(fitted)
}

# SuSiE limits the number of effects to the number of predictors. Pad only
# the exported columns so missing effects cannot change any fitted statistic.
susieEffectColumns <- function(effects, prefix) {
  values <- t(effects)
  missing <- 10L - ncol(values)
  if (missing > 0L) {
    values <- cbind(values, matrix(NA_real_, nrow = nrow(values), ncol = missing))
  }
  colnames(values) <- paste0(prefix, seq_len(ncol(values)))
  values
}

# Convert a susieR fitted object into output tables for credible sets, variants,
# and per-effect log-Bayes factors.
extractResults <- function(susie_object){
  credible_sets = susie_object$sets$cs
  phenotype_residual_sd <- if (is.null(susie_object$phenotype_residual_SD)) {
    NA_real_
  } else {
    as.double(susie_object$phenotype_residual_SD)
  }
  diagnostics <- susie_object$covariate_explained_variants
  flagged <- attr(diagnostics, "predictor_index", exact = TRUE)
  if (is.null(flagged) && length(diagnostics$variant_id)) {
    flagged <- which(susie_object$variant_id %in% diagnostics$variant_id)
    if (anyDuplicated(susie_object$variant_id[flagged])) {
      warning("This fit has repeated diagnostic labels without predictor indices. ",
              "All matching predictors receive the flag. Refit to distinguish them.",
              call. = FALSE)
    }
  }
  cs_list = list()
  susie_object$sets$purity = dplyr::as_tibble(susie_object$sets$purity) %>%
    dplyr::mutate(
      cs_id = rownames(susie_object$sets$purity),
      cs_size = NA,
      cs_log10bf = NA,
      overlapped = NA,
      has_covariate_explained_variant = FALSE
    )
  added_variants = c()
  for (index in seq_along(credible_sets)){
    cs_variants = credible_sets[[index]]
    cs_id = susie_object$sets$cs_index[[index]]
    susie_object$sets$purity$has_covariate_explained_variant[index] <-
      any(cs_variants %in% flagged)

    is_overlapped = any(cs_variants %in% added_variants)
    susie_object$sets$purity$overlapped[index] = is_overlapped
    susie_object$sets$purity$cs_size[index] = length(cs_variants)
    susie_object$sets$purity$cs_log10bf[index] = log10(exp(susie_object$lbf[cs_id]))
    if (!is_overlapped) {
      cs_list[[index]] = dplyr::tibble(cs_id = paste0("L", cs_id),
                                       .predictor_index = cs_variants)
      added_variants = append(added_variants, cs_variants)
    }
  }
  df = purrr::map_df(cs_list, identity)

  # Extract purity values for all non-overlapping credible sets.
  purity_res = susie_object$sets$purity

  #Sometimes all the PIP values are 0 and there are no purity values, then skip this step
  if(nrow(purity_res) > 0){
    purity_df = dplyr::as_tibble(purity_res) %>%
      dplyr::filter(!overlapped) %>%
      dplyr::mutate(
        cs_avg_r2 = mean.abs.corr^2,
        cs_min_r2 = min.abs.corr^2,
        low_purity = min.abs.corr < 0.5
      )  %>%
      dplyr::select(cs_id, cs_log10bf, cs_avg_r2, cs_min_r2, cs_size, low_purity,
                    has_covariate_explained_variant)
  } else{
    purity_df = dplyr::tibble()
  }
  
  # Extract posterior means, standard errors, and lbf variables.
  mean_vec = susieR::susie_get_posterior_mean(susie_object)
  sd_vec = susieR::susie_get_posterior_sd(susie_object)
  
  alpha_mat <- susieEffectColumns(susie_object$alpha, "alpha")
  mu_mat <- susieEffectColumns(susie_object$mu, "mu_")
  mu2_mat <- susieEffectColumns(susie_object$mu2, "mu2_")
  lbf_variable_mat <- susieEffectColumns(susie_object$lbf_variable, "lbf_variable")

  # Preserve the native variant PIP, including the fit's own prior threshold.
  # A credible-set assignment does not restrict the effects used in this PIP.
  posterior_df = dplyr::tibble(variant_id = rownames(alpha_mat),
                               .predictor_index = seq_len(nrow(alpha_mat)),
                               pip = susie_object$pip,
                               z = susie_object$z[,1],
                               posterior_mean = mean_vec, 
                               posterior_sd = sd_vec,
                               X_column_scale_factors = susie_object$X_column_scale_factors,
                               phenotype_residual_SD = phenotype_residual_sd) %>%
                 dplyr::bind_cols(purrr::map(list(alpha_mat, mu_mat, mu2_mat), dplyr::as_tibble))
  lbf_df = dplyr::tibble(variant_id = rownames(lbf_variable_mat)) %>%
    dplyr::bind_cols(dplyr::as_tibble(lbf_variable_mat))

  if (nrow(df) > 0 && nrow(purity_df) > 0) {
    cs_df = purity_df
    # Variant labels can repeat across physical predictors. Native CS members
    # use predictor column indices, so keep these indices until after the join.
    variant_df = dplyr::left_join(posterior_df, df, by = ".predictor_index") %>%
      dplyr::select(-.predictor_index) %>%
      dplyr::left_join(cs_df, by = "cs_id") %>%
      dplyr::mutate(has_covariate_explained_variant =
                      dplyr::coalesce(has_covariate_explained_variant, FALSE))
  } else{
    cs_df = NULL
    variant_df = NULL
    lbf_df = NULL
  }

  return(list(cs_df = cs_df, variant_df = variant_df, lbf_df = lbf_df))
}

# Build connected components across credible sets and keep the highest-PIP
# representative variant per component.
make_connected_components_from_cs <- function(susie_all_df, z_threshold = 3, cs_size_threshold = 10) {
  # Filter the credible sets by Z-score and size
  susie_filt_all <- susie_all_df %>%
    dplyr::group_by(group_id) %>%
    dplyr::mutate(max_abs_z = max(abs(z))) %>%
    dplyr::filter(max_abs_z > z_threshold, cs_size < cs_size_threshold) %>%
    dplyr::ungroup()
  
  susie_highest_pip_per_cc <- data.frame()
  
  uniq_groups = susie_filt_all$group_id %>% base::unique()
  # make the ranges object in order to find overlaps
  for (uniq_group in uniq_groups) {
    susie_filt <- susie_filt_all %>% dplyr::filter(group_id == uniq_group)
    message("Processing CC of group_id: ", uniq_group)

    cs_ranges = GenomicRanges::GRanges(
      seqnames = susie_filt$chromosome,
      ranges = IRanges::IRanges(start = susie_filt$position, end = susie_filt$position),
      strand = "*",
      mcols = data.frame(molecular_trait_id = susie_filt$molecular_trait_id, variant_id = susie_filt$variant, group_id = susie_filt$group_id)
    )
    
    # find overlaps and remove the duplicated
    olaps <- GenomicRanges::findOverlaps(cs_ranges, cs_ranges, ignore.strand = TRUE) %>%
      GenomicRanges::as.data.frame() %>%
      dplyr::filter(queryHits <= subjectHits)
    
    # change variant sharing into credible set sharing 
    # not to have multiple connected components of variants but credible sets
    olaps <- olaps %>% dplyr::mutate(cs_mol_1 = cs_ranges$mcols.molecular_trait_id[queryHits], cs_mol_2 = cs_ranges$mcols.molecular_trait_id[subjectHits])
    edge_list <- olaps %>% dplyr::select(cs_mol_1, cs_mol_2) %>% BiocGenerics::unique() %>% base::as.matrix()
    
    # make the graph of connected components
    g <- igraph::graph_from_edgelist(edge_list, directed = FALSE)
    g_cc <- igraph::components(g)
    
    # turn connected components graph into data frame
    cc_df <- data.frame(cc_membership_no = g_cc$membership, 
                        molecular_trait_id = g_cc$membership %>% names()) 
    
    susie_highest_pip_per_cc_temp <- susie_filt %>% 
      dplyr::left_join(cc_df, by = "molecular_trait_id") %>% 
      dplyr::group_by(cc_membership_no) %>% 
      dplyr::arrange(-pip) %>% 
      dplyr::slice(1) %>% 
      dplyr::ungroup()
    
    susie_highest_pip_per_cc <- susie_highest_pip_per_cc %>% base::rbind(susie_highest_pip_per_cc_temp)
  }
  
  return(susie_highest_pip_per_cc)
}

# Assign n items into fixed-size batches.
splitIntoBatches <- function(n, batch_size){
  n_batches = ceiling(n/batch_size)
  batch_ids = rep(seq(1:n_batches), each = batch_size)[1:n]
  return(batch_ids)
}

# Select the items belonging to one chunk among n_chunks total chunks.
splitIntoChunks <- function(chunk_number, n_chunks, n_total){
  chunk_size = max(1,floor(n_total/(n_chunks)))
  batches = splitIntoBatches(n_total,chunk_size)
  batches[batches > n_chunks] = seq(from = 1, to = length(batches[batches > n_chunks]))
  selected_batch = batches == chunk_number
  return(selected_batch)
}
