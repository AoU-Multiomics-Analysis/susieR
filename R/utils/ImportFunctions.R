# Shared import and input-normalization helpers used by the fine-mapping and
# cross-validation entrypoint scripts. These functions convert Terra/WDL input
# files into matrices, metadata tables, and lists expected by the SuSiE code.

# R can convert incomplete exponents such as '1e-' to a number.
.decimal_pattern <- "^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$"

# Read IDs as text so that a headerless file keeps its first variant.
ImportVariantList <- function(VariantListPath) {
  tbl <- suppressWarnings(readr::read_tsv(
    VariantListPath, col_names = FALSE, trim_ws = TRUE,
    col_types = readr::cols(.default = readr::col_character())
  ))
  if (ncol(tbl) != 1L || nrow(readr::problems(tbl))) {
    stop("VariantList must contain one column of variant IDs", call. = FALSE)
  }
  ids <- tbl[[1L]]
  headers <- c("variant", "variants", "variant_id", "id", "snp")
  if (length(ids) && tolower(ids[[1L]]) %in% headers) ids <- ids[-1L]
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || any(grepl("[[:space:]]", ids))) {
    stop("VariantList must contain nonempty variant IDs without spaces", call. = FALSE)
  }
  ids
}

# Read plain TSV fields as text and use the original base type conversion.
# Other formats retain the original parser, including its warnings and errors.
readQtlCovariateTable <- function(path) {
  read_original <- function() {
    read.table(path, check.names = FALSE, header = TRUE, stringsAsFactors = FALSE)
  }
  # Restrict this path to regular ASCII TSV input. Quotes, comments, other
  # whitespace, encodings, and unequal field counts need read.table's rules.
  parse_regular <- function() {
    lines <- readLines(path)
    lines <- lines[nzchar(lines)]
    if (length(lines) < 2L ||
        any(grepl("[^\t!-~]|['\"#]", lines, useBytes = TRUE)) ||
        any(grepl("\t\t|^\t|\t$", lines))) {
      return(NULL)
    }
    field_counts <- lengths(regmatches(lines, gregexpr("\t", lines, fixed = TRUE)))
    if (field_counts[[1L]] == 0L || any(field_counts != field_counts[[1L]])) {
      return(NULL)
    }
    parsed <- data.table::fread(
      path, sep = "\t", header = TRUE, colClasses = "character",
      na.strings = "NA", check.names = FALSE, data.table = FALSE
    )
    # fread replaces a literal NA header. Keep every explicit sample name.
    names(parsed) <- strsplit(lines[[1L]], "\t", fixed = TRUE)[[1L]]
    parsed[] <- purrr::map(parsed, ~ type.convert(.x, as.is = TRUE))
    parsed
  }
  # A warning from either reader or type conversion makes the fast path
  # uncertain. Let the original parser report the input's actual conditions.
  parsed <- tryCatch(
    parse_regular(),
    warning = function(condition) NULL,
    error = function(condition) NULL
  )
  if (is.null(parsed)) return(read_original())
  parsed
}

# Check sample IDs before an intersection or data-frame conversion can hide duplicates.
.validatePgenSampleIds <- function(sample_ids, label) {
  if (!is.character(sample_ids) || !length(sample_ids) || anyNA(sample_ids) ||
      any(!nzchar(sample_ids)) || any(grepl("[\r\n]", sample_ids)) ||
      anyDuplicated(sample_ids)) {
    stop(label, " must contain unique, nonempty sample ID strings", call. = FALSE)
  }
  invisible(TRUE)
}

# Select the genotype/molecular trait intersection without a covariate-based subset.
inferPgenSampleMetadata <- function(genotype_sample_ids, molecular_sample_ids,
                                    covariate_sample_ids) {
  .validatePgenSampleIds(genotype_sample_ids, "Genotype sample IDs")
  .validatePgenSampleIds(molecular_sample_ids, "Molecular trait sample IDs")
  .validatePgenSampleIds(covariate_sample_ids, "Covariate sample IDs")
  sample_ids <- genotype_sample_ids[genotype_sample_ids %in% molecular_sample_ids]
  if (!length(sample_ids)) {
    stop("No shared genotype and molecular trait sample IDs", call. = FALSE)
  }
  missing_covariates <- !sample_ids %in% covariate_sample_ids
  if (any(missing_covariates)) {
    stop("Covariates are missing retained sample IDs (", sum(missing_covariates),
         " samples)", call. = FALSE)
  }
  tibble::tibble(sample_id = sample_ids, genotype_id = sample_ids, qtl_group = "ALL")
}

# Load QTL covariates and orient them as a sample x covariate numeric matrix.
importQtlmapCovariates <- function(covariates_path,load_colnames = FALSE,
                                    validate_sample_ids = FALSE){
  pc_matrix = readQtlCovariateTable(covariates_path)
  if (isTRUE(validate_sample_ids)) {
    .validatePgenSampleIds(names(pc_matrix)[-1L], "Covariate sample IDs")
  }
  col_names <-  pc_matrix %>% pull(ID)
  pc_transpose = t(pc_matrix[,-1])
  colnames(pc_transpose) = pc_matrix$SampleID
  pc_df = dplyr::mutate(as.data.frame(pc_transpose), genotype_id = rownames(pc_transpose)) %>%
    dplyr::as_tibble() %>% 
    dplyr::select(genotype_id, dplyr::everything())
  
  # Drop the sample ID column and preserve sample IDs as row names for later
  # alignment with expression and genotype matrices.
  pc_matrix = as.matrix(dplyr::select(pc_df,-genotype_id))
  rownames(pc_matrix) = pc_df$genotype_id
  if (load_colnames == TRUE) {
      colnames(pc_matrix) <- col_names
  }
  return(pc_matrix)
}

# Load tensorQTL permutation output and add the fields expected downstream.
importQtlmapPermutedPvalues <- function(perm_path) {
  # Keep empty TSV fields in place. Also accept space-delimited tables.
  header <- readLines(perm_path, n = 1L, warn = FALSE)
  sep <- if (length(header) && grepl("\t", header, fixed = TRUE)) "\t" else ""
  columns <- scan(text = header, what = "", sep = sep, na.strings = character(), quiet = TRUE)
  if (sum(columns == "qval") != 1L || sum(columns == "phenotype_id") != 1L) {
    stop("QTL results must have one qval and one phenotype_id column", call. = FALSE)
  }
  tbl <- read.table(
    perm_path, sep = sep, check.names = FALSE, header = TRUE, row.names = NULL, comment.char = "",
    stringsAsFactors = FALSE, colClasses = c(phenotype_id = "character", qval = "character")
  )
  # read.table can interpret an extra field as a row name and shift the qval column.
  if (ncol(tbl) != length(columns)) {
    stop("QTL data rows must match the header width", call. = FALSE)
  }
  raw <- trimws(tbl$qval)
  raw[raw %in% c("", "NA")] <- NA_character_
  values <- suppressWarnings(as.numeric(raw))
  invalid <- which(!is.na(raw) & (!grepl(.decimal_pattern, raw) | !is.finite(values) |
                                  values < 0 | values > 1))
  if (length(invalid)) {
    stop("Invalid qval at data row ", invalid[[1L]],
         ". Use a number from 0 to 1, NA, or an empty field.", call. = FALSE)
  }
  tbl %>%
    dplyr::as_tibble() %>%
    dplyr::mutate(qval = .env$values, p_fdr = qval, group_id = phenotype_id)
}

parseLeafCutterClusterId <- function(phenotype_ids) {
  phenotype_ids <- as.character(phenotype_ids)
  cluster_matches <- regexpr("clu_[^:]+", phenotype_ids, perl = TRUE)
  cluster_match_lengths <- attr(cluster_matches, "match.length")
  cluster_ids <- rep(NA_character_, length(phenotype_ids))
  matched <- cluster_matches > 0
  cluster_ids[matched] <- substring(
    phenotype_ids[matched],
    cluster_matches[matched],
    cluster_matches[matched] + cluster_match_lengths[matched] - 1
  )
  cluster_ids[!matched] <- phenotype_ids[!matched]
  cluster_ids
}

selectTopPhenotypePerCluster <- function(phenotype_table, preferred_pvalue_column = "qval") {
  pvalue_candidates <- unique(c(
    preferred_pvalue_column,
    "pval_beta",
    "pval_perm",
    "pval_nominal",
    "pval_true_df",
    "qval",
    "p_fdr"
  ))
  pvalue_column <- pvalue_candidates[pvalue_candidates %in% colnames(phenotype_table)][1]

  if (is.na(pvalue_column)) {
    stop(
      "No usable p-value column found for selecting top phenotype per cluster. Tried: ",
      paste(pvalue_candidates, collapse = ", ")
    )
  }

  message("Selecting strongest phenotype per LeafCutter cluster using column: ", pvalue_column)
  ranked_table <- phenotype_table %>%
    dplyr::mutate(
      cluster_id = parseLeafCutterClusterId(phenotype_id),
      cluster_pvalue = suppressWarnings(as.numeric(.data[[pvalue_column]])),
      cluster_pvalue_missing = is.na(cluster_pvalue),
      phenotype_tiebreak = as.character(phenotype_id)
    ) %>%
    dplyr::arrange(cluster_id, cluster_pvalue_missing, cluster_pvalue, phenotype_tiebreak) %>%
    dplyr::group_by(cluster_id) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::select(-cluster_pvalue, -cluster_pvalue_missing, -phenotype_tiebreak)

  message(
    "Selected ",
    nrow(ranked_table),
    " representative phenotypes across ",
    dplyr::n_distinct(ranked_table$cluster_id),
    " clusters from ",
    nrow(phenotype_table),
    " candidate phenotypes"
  )
  ranked_table
}


# Group samples by ancestry and create balanced cross-validation fold IDs.
CreateCVFoldsMetadata <- function(SampleMetadataPath,AncestryDf,nFolds = 5) {
require(caret)
SampleMetadata <- readr::read_tsv(SampleMetadataPath, col_types = readr::cols(.default = "c"),
                                  na = character()) %>%
        dplyr::rename('sample_id' =1 ) %>% 
        mutate(genotype_id = sample_id,qtl_group = 'ALL') %>% 
        left_join(mutate(AncestryDf, research_id = as.character(research_id)),
                  by = c('sample_id' = 'research_id')) %>%
        group_by(ancestry_pred_other) %>%
        group_modify(~ {
            .x$fold <- createFolds(seq_len(nrow(.x)), k = nFolds, list = FALSE)
            .x
        }) %>%
        ungroup()
SampleMetadata
}

# Load sample ancestry labels used for per-ancestry MAF filtering and CV folds.
LoadAncestryData <- function(AncestryPath) {
message('Loading ancestry data')
readr::read_tsv(AncestryPath, col_types = readr::cols_only(
    research_id = "c", ancestry_pred_other = "c"), na = character()) %>%
    mutate(ancestry_pred_other = na_if(na_if(ancestry_pred_other, ""), "NA"))
}

# Load the serialized CV metadata/PC object generated by PrepSusieCVPCs.R.
LoadCVData <- function(CVobj) {
#require(qs2)
message('Loading CV PCs and metadata ')
CVDat <- readRDS(CVobj)
}

# Load extra genotype features, such as structural variants, for optional
# inclusion in fine-mapping.
ImportAdditionalGenotypes <- function(AdditionalGenotypesBed) {
  # Only sample values have missing codes. Keep IDs such as 001 and NA intact.
  features <- readr::read_tsv(
    AdditionalGenotypesBed, col_types = readr::cols(.default = readr::col_character()),
    na = character(), name_repair = "minimal", trim_ws = FALSE, progress = FALSE
  )
  if (ncol(features) < 4L || nrow(readr::problems(features)) > 0L) {
    stop("Additional genotypes require three metadata fields and one or more sample fields per row",
         call. = FALSE)
  }
  names(features)[1:3] <- c("variant_id", "phenotype_id", "feature_type")
  samples <- names(features)[-(1:3)]
  .validatePgenSampleIds(trimws(samples, whitespace = "[ \t]"), "Additional genotype sample IDs")
  if (anyDuplicated(names(features))) {
    stop("Additional genotype sample IDs conflict with metadata columns", call. = FALSE)
  }
  if (any(!nzchar(trimws(features$variant_id))) || any(!nzchar(trimws(features$phenotype_id)))) {
    stop("Additional genotypes require nonempty variant and phenotype IDs", call. = FALSE)
  }
  # Parse once before selecting genes. A character column in data.matrix()
  # would encode calls as factor levels that vary with the selected rows.
  features[samples] <- purrr::map(seq.int(4L, ncol(features)), function(column) {
    values <- trimws(features[[column]])
    values[values %in% c("", "NA", ".")] <- NA_character_
    calls <- suppressWarnings(as.double(values))
    invalid <- which(!is.na(values) & (!grepl(.decimal_pattern, values) | !is.finite(calls)))
    if (length(invalid)) {
      stop("Invalid additional genotype at data row ", invalid[[1L]],
           ", column ", column, ". Expected a finite number, NA, . or an empty field.",
           call. = FALSE)
    }
    calls
  })
  features
}

# Keep sample columns for the intersection even when a gene has no extra rows.
additionalGenotypesForGene <- function(additional_table, phenotype_ids) {
  if (is.null(additional_table)) return(NULL)
  calls <- additional_table |>
    dplyr::filter(.data$phenotype_id %in% .env$phenotype_ids) |>
    dplyr::select(-2, -3) |>
    tibble::column_to_rownames("variant_id") |>
    as.matrix()
  # as.matrix() defaults to logical when the data frame has no rows.
  if (!nrow(calls)) storage.mode(calls) <- "double"
  if (!is.numeric(calls)) stop("Additional genotype values must be numeric", call. = FALSE)
  calls
}

reportPhenotypeIdPreview <- function(phenotype_ids, label, max_ids = 20) {
    phenotype_ids <- unique(as.character(phenotype_ids))
    phenotype_ids <- phenotype_ids[!is.na(phenotype_ids) & phenotype_ids != ""]
    message(label, ": ", length(phenotype_ids), " unique ID(s)")
    if (length(phenotype_ids) > 0) {
        message("First ", min(max_ids, length(phenotype_ids)), " ", label, ":")
        for (phenotype_id in utils::head(phenotype_ids, max_ids)) {
            message("  ", phenotype_id)
        }
        if (length(phenotype_ids) > max_ids) {
            message("  ... (", length(phenotype_ids) - max_ids, " additional ID(s) not shown)")
        }
    }
    invisible(phenotype_ids)
}

reportPhenotypeMatchDiagnostics <- function(requested_phenotype_id,
                                            phenotype_bed_ids,
                                            tensorqtl_ids,
                                            max_ids = 20) {
    requested_phenotype_id <- as.character(requested_phenotype_id)
    if (length(requested_phenotype_id) == 0 ||
        is.na(requested_phenotype_id[[1]]) ||
        requested_phenotype_id[[1]] == "") {
        requested_phenotype_id <- "<not supplied>"
    }

    message("Requested phenotype ID(s): ", requested_phenotype_id[[1]])
    phenotype_bed_ids <- reportPhenotypeIdPreview(
        phenotype_bed_ids,
        "available phenotype IDs in phenotype BED",
        max_ids = max_ids
    )
    tensorqtl_ids <- reportPhenotypeIdPreview(
        tensorqtl_ids,
        "available phenotype IDs in TensorQTL permutations",
        max_ids = max_ids
    )
    shared_ids <- intersect(phenotype_bed_ids, tensorqtl_ids)
    reportPhenotypeIdPreview(
        shared_ids,
        "phenotype IDs shared between phenotype BED and TensorQTL permutations",
        max_ids = max_ids
    )

    if (requested_phenotype_id[[1]] != "<not supplied>") {
        bed_substring_matches <- phenotype_bed_ids[
            grepl(requested_phenotype_id[[1]], phenotype_bed_ids, fixed = TRUE)
        ]
        tensorqtl_substring_matches <- tensorqtl_ids[
            grepl(requested_phenotype_id[[1]], tensorqtl_ids, fixed = TRUE)
        ]

        reportPhenotypeIdPreview(
            bed_substring_matches,
            "phenotype BED substring fallback matches",
            max_ids = max_ids
        )
        reportPhenotypeIdPreview(
            tensorqtl_substring_matches,
            "TensorQTL substring fallback matches",
            max_ids = max_ids
        )

        if (length(bed_substring_matches) > 0 || length(tensorqtl_substring_matches) > 0) {
            message("If the substring fallback matches are intended, rerun with MatchPhenotypeIDSubstring=true.")
        }
    }

    invisible(NULL)
}

# Main data loader used by susie.R and ComputeR2Susie.R. It validates required
# inputs, loads molecular/covariate/QTL data, and returns a named list that is
# injected into the caller environment.
LoadData <- function(opt_list) {
    require(data.table)
    message('Loading molecular data')
    
    if (is.null(opt_list$expression_matrix)) {
        stop('molecular data file is missing')
    }
    if (is.null(opt_list$phenotype_list)) {
        stop('tensorQTL file is missing')
    }
    if (is.null(opt_list$covariates)) {
        stop('Covariates file is missing')
    }
    if (is.null(opt_list$genotype_matrix)) {
        stop('Genotype file is missing')
    }
     
    infer_samples <- is.null(opt_list$sample_meta) && !is.null(opt_list$genotype_sample_ids)
    expression_matrix = fread(opt_list$expression_matrix,header = TRUE)
    if (!is.null(opt_list$pgen_phenotype_metadata)) {
        # PGEN planning and loading must use the same metadata parser. Replace
        # these four columns only; keep fread's sample values and missing codes.
        pgen_metadata <- opt_list$pgen_phenotype_metadata
        if (!is.data.frame(pgen_metadata) ||
            !identical(names(pgen_metadata), c("chromosome", "start", "end", "phenotype_id")) ||
            !all(vapply(pgen_metadata, is.character, logical(1))) ||
            ncol(expression_matrix) < 4L) {
            stop("PGEN phenotype metadata schema must be chromosome, start, end, phenotype_id text columns",
                 call. = FALSE)
        }
        if (nrow(pgen_metadata) != nrow(expression_matrix)) {
            stop("PGEN phenotype metadata row count does not match the molecular matrix",
                 call. = FALSE)
        }
        data.table::set(expression_matrix, j = seq_len(4L), value = as.list(pgen_metadata))
    }
    if (infer_samples || !is.null(opt_list$sample_meta)) {
        # fread treats a literal NA header as missing. Keep exact TSV headers
        # for sample inference without changing its parsing of phenotype values.
        molecular_headers <- names(readr::read_tsv(
            opt_list$expression_matrix, n_max = 0L,
            col_types = readr::cols(.default = readr::col_character()),
            na = character(), name_repair = "minimal", show_col_types = FALSE
        ))
        if (length(molecular_headers) != ncol(expression_matrix)) {
            stop("Molecular trait headers do not match the matrix columns", call. = FALSE)
        }
        if (infer_samples) {
            .validatePgenSampleIds(opt_list$genotype_sample_ids, "Genotype sample IDs")
        }
        .validatePgenSampleIds(molecular_headers[-(1:4)], "Molecular trait sample IDs")
        names(expression_matrix) <- molecular_headers
    }
    expression_matrix = expression_matrix %>% dplyr::rename('phenotype_id' = 4)
    subset_matrix <- expression_matrix %>% select(1,2,3,4)
    print(colnames(subset_matrix))
    message('Loading covariates')
    
    if(!is.null(opt_list$cv_meta)) {
        covariates_matrix = importQtlmapCovariates(opt_list$covariates,load_colnames = TRUE,
                                                  validate_sample_ids = TRUE)
    } else {
        covariates_matrix = importQtlmapCovariates(opt_list$covariates,load_colnames = FALSE,
                                                  validate_sample_ids = TRUE)
    }
    exclude_cov = apply(covariates_matrix, 2, sd) != 0
    covariates_matrix <- covariates_matrix[, exclude_cov, drop = FALSE]

    # Convert BED columns into phenotype metadata required by eQTLUtils.
    # Use the interval midpoint so 1 bp site/TSS intervals and already-expanded
    # phenotype windows both fine-map around the feature center.
    phenotype_meta<- expression_matrix %>% 
        select(1,2,3,4) %>% 
        dplyr::rename('chromosome' = 1,'phenotype_start' = 2,'phenotype_end' = 3) %>%
        mutate(
            phenotype_start = suppressWarnings(as.numeric(phenotype_start)),
            phenotype_end = suppressWarnings(as.numeric(phenotype_end)),
            phenotype_pos = dplyr::if_else(
                !is.na(phenotype_start) & !is.na(phenotype_end),
                floor((phenotype_start + phenotype_end) / 2),
                phenotype_start
            )
        ) %>%
        mutate(strand  = 1) %>% 
        mutate(gene_id = phenotype_id,group_id = phenotype_id) %>%
        select(phenotype_id,group_id,gene_id,chromosome,phenotype_pos,phenotype_start,phenotype_end,strand)
    expanded_interval_count <- sum(
        phenotype_meta$phenotype_id != "skip" &
        !is.na(phenotype_meta$phenotype_start) &
        !is.na(phenotype_meta$phenotype_end) &
        (phenotype_meta$phenotype_end - phenotype_meta$phenotype_start) > 1
    )
    if (expanded_interval_count > 0) {
        message(
            "Detected ",
            expanded_interval_count,
            " phenotype BED intervals wider than 1 bp; using interval midpoint as the feature coordinate"
        )
    }
    # Convert the sample list into the sample metadata shape required by
    # eQTLUtils; CV workflows can omit this because metadata is stored in CV RDS.
    message('Loading sample metadata')
    if(is.null(opt_list$cv_meta) && is.null(opt_list$sample_meta) && !infer_samples) {
          stop('Sample metadata missing')
        }  
    if (!is.null(opt_list$sample_meta)) {
            sample_metadata <- readr::read_tsv(
                opt_list$sample_meta, col_types = readr::cols(.default = "c"),
                na = character()
            ) %>%
                dplyr::rename(sample_id = 1) %>%
                dplyr::mutate(genotype_id = sample_id, qtl_group = "ALL")
            .validatePgenSampleIds(sample_metadata$sample_id, "SampleList IDs")
            }else if (infer_samples) {
            sample_metadata <- inferPgenSampleMetadata(
                opt_list$genotype_sample_ids, names(expression_matrix)[-(1:4)],
                rownames(covariates_matrix)
            )
            message("Selected ", nrow(sample_metadata),
                    " shared genotype and molecular trait samples in PSAM order")
            }else {
            sample_metadata <- NULL
        }
    if (!is.null(opt_list$cv_meta)) {
            cv_meta <- LoadCVData(opt_list$cv_meta)  
                        
            }else {
            cv_meta <- NULL
        }
    # Import permutation p-values from tensorQTL and keep only phenotypes that
    # pass the current FDR threshold.
    message('Loading QTL stats')
    
    
    phenotype_table_all <- importQtlmapPermutedPvalues(opt_list$phenotype_list)
    phenotype_table = phenotype_table_all %>%
        dplyr::filter(phenotype_id %in% expression_matrix$phenotype_id)

    filtered_list = dplyr::filter(phenotype_table, p_fdr < 0.05)
    if (nrow(phenotype_table) == 0 || nrow(filtered_list) == 0) {
        reportPhenotypeMatchDiagnostics(
            requested_phenotype_id = opt_list$out_prefix,
            phenotype_bed_ids = expression_matrix$phenotype_id,
            tensorqtl_ids = phenotype_table_all$phenotype_id
        )
    }
    if (isTRUE(opt_list$select_top_phenotype_per_cluster)) {
        filtered_list <- selectTopPhenotypePerCluster(
            filtered_list,
            preferred_pvalue_column = opt_list$top_phenotype_pvalue_column
        )
        phenotype_list = filtered_list %>%
            dplyr::select(group_id, phenotype_id) %>%
            dplyr::distinct()
    } else {
        phenotype_list = dplyr::semi_join(
            phenotype_table %>% dplyr::select(group_id, phenotype_id) %>% dplyr::distinct(),
            filtered_list %>% dplyr::select(group_id) %>% dplyr::distinct(),
            by = "group_id"
        )
    }
    message("Number of phenotypes included for analysis: ", nrow(phenotype_list))
    if (nrow(phenotype_list) == 0) {
        stop('No phenotypes found matching between phenotype table and expression matrix after filtering')
    }

    if (!is.null(opt_list$AncestryMetadata)) {
        AncestryDf <- LoadAncestryData(opt_list$AncestryMetadata)
    }else {
        AncestryDf <- NULL
    }
    #if (!is.null(opt_list$n_folds)) {
        #n_folds <- as.numeric(opt_list$n_folds) 
        #}else {
        #n_folds <- NULL
    #}
   
    # Collect scalar inputs and optional filters in a single output list for the
    # entrypoint scripts.
    genotype_file <- opt_list$genotype_matrix
    cis_distance <- as.numeric(opt_list$cisdistance)
    output_prefix <- opt_list$out_prefix
    n_folds <- opt_list$n_folds
    variant_list <- opt_list$VariantList
    MAF_threshold <- opt_list$MAF
    region_df <- phenotype_meta %>% 
                    filter(phenotype_id %in% phenotype_list$phenotype_id) %>% 
                    transmute(phenotype_id,region = paste0(chromosome,':',
                                                           phenotype_pos - cis_distance,'-',
                                                           phenotype_pos + cis_distance))
    if (!is.null(opt_list$AdditionalGenotypesBed)) {
        # Additional genotypes are subset to phenotypes being fine-mapped and
        # stored as a variant x sample matrix before merging into dosage data.
        message('Loading additional genotypes')
        additional_genotypes <- ImportAdditionalGenotypes(opt_list$AdditionalGenotypesBed) |>
            additionalGenotypesForGene(phenotype_list$phenotype_id)
    } else {
        additional_genotypes <- NULL
    } 

    OutList <- list(
        covariates_matrix = covariates_matrix,
        phenotype_table = phenotype_table,
        phenotype_meta = phenotype_meta,
        filtered_list = filtered_list,
        phenotype_list = phenotype_list,
        expression_matrix = expression_matrix,
        variant_list = variant_list,
        MAF_threshold = MAF_threshold,
        AncestryDf = AncestryDf,
        output_prefix = output_prefix,
        cis_distance = cis_distance,
        genotype_file = genotype_file,
        sample_metadata = sample_metadata,
        region_df = region_df,
        cv_meta = cv_meta,
        additional_genotypes = additional_genotypes
        )
    OutList
}
