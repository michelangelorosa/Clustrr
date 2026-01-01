#' Loads Gene Expression Data from Files, Gemma or Existing R Objects
#'
#' This is the primary input function for the Clustrr package. It serves as a
#' "Smart Loader" that determines the source type (Gemma database,
#' flat files, or an existing ExpressionSet object) and loads the data into
#' a \code{\linkS4class{SummarizedExperiment}} object for downstream analysis.
#'
#' @param expression_file Optional; character string. Path to the file
#'   containing the expression matrix (.csv, .tsv, .xls, .xlsx).
#'   Expected format: Genes in rows (ID in first column), Samples in columns.
#' @param annotation_file Optional; character string. Path to the file
#'   containing sample metadata. **Required** if \code{expression_file}
#'   is provided.
#' @param geo_accession Optional; character string. A GEO Series accession
#'   (eg, "GSE34404"). Data will be retrieved from the Gemma database.
#' @param expression_object Optional; an existing
#'   \code{\linkS4class{ExpressionSet}} object.
#'
#' @return A \code{\linkS4class{SummarizedExperiment}} object. The primary
#'   assay is named 'raw_counts' and sample metadata is stored in \code{colData}.
#'
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom Biobase ExpressionSet
#'
#' @examples
#' \dontrun{
#' # 1. Load via Gemma API (using a GEO ID)
#' se_gemma <- loadExpressionData(geo_accession = "GSE34404")
#' }
#'
#' # 2. Load from local flat files
#' expr_path <- system.file("extdata", "expr.csv", package = "Clustrr")
#' annot_path <- system.file("extdata", "meta.csv", package = "Clustrr")
#'
#' if (file.exists(expr_path) && file.exists(annot_path)) {
#'   se_files <- loadExpressionData(expression_file = expr_path,
#'                                  annotation_file = annot_path)
#' }
#'
#' @export
loadExpressionData <- function(expression_file = NULL,
                               annotation_file = NULL,
                               geo_accession = NULL,
                               expression_object = NULL) {

  # Check that exactly one input method is used
  # logical check: returns TRUE if the argument is NOT null
  inputs_provided <- c(
    files = !is.null(expression_file) && !is.null(annotation_file),
    geo = !is.null(geo_accession),
    object = !is.null(expression_object)
  )

  if (sum(inputs_provided) != 1) {
    stop("Please specify exactly one method of input: a GEO accession, a pair of flat files (expression + annotation), or an ExpressionSet object.")
  }

  se <- NULL

  if (inputs_provided["geo"]) {
    message("Input detected: GEO ID (retrieving via Gemma).")
    se <- .readGEMMAToSE(geo_accession)

  } else if (inputs_provided["files"]) {
    message("Input detected: Flat files.")
    se <- .readFlatFilesToSE(expression_file, annotation_file)

  } else if (inputs_provided["object"]) {
    message("Input detected: ExpressionSet object.")
    se <- .convertExpressionSetToSE(expression_object)
  }

  se <- .standardizeAssayNames(se)

  return(se)
}

# --------------------------------------------------------------------------
# INTERNAL HELPER FUNCTIONS (Not exported)
# --------------------------------------------------------------------------

#' Internal helper to read flat files
#'
#' @param expression_path Path to expression file.
#' @param annotation_path Path to metadata file.
#'
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom readr read_csv read_tsv
#' @importFrom readxl read_excel
#' @importFrom S4Vectors DataFrame
#' @importFrom tools file_ext
#' @noRd
.readFlatFilesToSE <- function(expression_path, annotation_path) {

  # Local helper to switch between readr and readxl
  .read_data_file <- function(file_path) {
    ext <- tolower(tools::file_ext(file_path))

    data_df <- tryCatch({
      if (ext %in% c("xls", "xlsx")) {
        # readxl returns a tibble, convert to dataframe
        df <- readxl::read_excel(file_path, col_names = TRUE)
      } else if (ext == "tsv") {
        df <- readr::read_tsv(file_path, show_col_types = FALSE)
      } else if (ext %in% c("csv", "txt", "")) {
        df <- readr::read_csv(file_path, show_col_types = FALSE)
      } else {
        stop(paste("Unsupported file format:", ext))
      }
      return(as.data.frame(df))
    }, error = function(e) {
      stop(paste("Error reading file", file_path, ":", e$message))
    })

    return(data_df)
  }
  # Common pathway
  # 1. Read Expression Data
  expr_data_df <- .read_data_file(expression_path)

  if (ncol(expr_data_df) < 3) {
    stop("Expression file must have at least two columns (GeneID and one sample).")
  }

  # Assume first column is Gene ID
  gene_ids <- as.character(expr_data_df[[1]])
  # Convert rest to matrix
  expr_matrix <- as.matrix(expr_data_df[, -1, drop = FALSE])
  rownames(expr_matrix) <- gene_ids

  # 2. Read Sample Annotation
  annot_data_df <- .read_data_file(annotation_path)

  if (ncol(annot_data_df) < 1) {
    stop("Annotation file must have at least one column (SampleID).")
  }

  # Assume first column is Sample ID
  sample_ids <- as.character(annot_data_df[[1]])
  annot_df <- as.data.frame(annot_data_df[, -1, drop = FALSE])
  rownames(annot_df) <- sample_ids

  # 3. Validation
  expr_sample_names <- colnames(expr_matrix)
  annot_sample_names <- rownames(annot_df)

  if (length(expr_sample_names) != length(annot_sample_names)) {
    stop(paste0("Mismatch in sample count. Expression Matrix has ",
                length(expr_sample_names), " samples, but Annotation has ",
                length(annot_sample_names), " samples."))
  }

  # Logic to check alignment and reorder if necessary
  if (!all(expr_sample_names == annot_sample_names)) {
    if (all(sort(expr_sample_names) == sort(annot_sample_names))) {
      message("Sample order mismatch detected. Reordering expression matrix columns to match annotation rows.")
      expr_matrix <- expr_matrix[, annot_sample_names, drop = FALSE]
    } else {
      # Identify mismatches
      missing_in_annot <- setdiff(expr_sample_names, annot_sample_names)
      missing_in_expr <- setdiff(annot_sample_names, expr_sample_names)
      stop(paste("Sample IDs do not match.",
                 "\nIn Expression but not Annotation:", paste(missing_in_annot, collapse=", "),
                 "\nIn Annotation but not Expression:", paste(missing_in_expr, collapse=", ")))
    }
  }

  # 4. Create SummarizedExperiment
  if (!is.numeric(expr_matrix)) {
    stop("Expression data matrix contains non-numeric values. Check if your file has extra headers or metadata columns.")
  }

  # Use S4Vectors DataFrame for Bioconductor standard compliance
  colData_SE <- S4Vectors::DataFrame(annot_df)
  rowData_SE <- S4Vectors::DataFrame(
    feature_id = rownames(expr_matrix),
    row.names = rownames(expr_matrix)
  )

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(raw_counts = expr_matrix),
    colData = colData_SE,
    rowData = rowData_SE
  )

  return(se)
}

#' Standardize Assay Names to 'raw_counts'
#' @noRd
.standardizeAssayNames <- function(se) {
  assay_names <- names(SummarizedExperiment::assays(se))

  # 1. If 'raw_counts' is already there, do nothing
  if ("raw_counts" %in% assay_names) {
    return(se)
  }

  # 2. If there is exactly one assay, rename it to 'raw_counts'
  if (length(assay_names) == 1) {
    message(paste0("Renaming single assay '", assay_names, "' to 'raw_counts'"))
    names(SummarizedExperiment::assays(se)) <- "raw_counts"
    return(se)
  }

  # 3. If 'exprs' exists (common in Bioconductor), rename that specifically
  if ("exprs" %in% assay_names) {
    idx <- which(assay_names == "exprs")
    names(SummarizedExperiment::assays(se))[idx] <- "raw_counts"
    message("Renaming 'exprs' assay to 'raw_counts'")
    return(se)
  }

  # 4. If multiple assays exist and we don't know which is which, warn the user
  if (length(assay_names) > 1) {
    warning(paste("Multiple assays found (", paste(assay_names, collapse=", "),
                  "). Downstream functions may expect 'raw_counts'."))
  }

  return(se)
}

#' Internal helper to convert ExpressionSet to SummarizedExperiment
#'
#' @param eset An \code{\linkS4class{ExpressionSet}} object.
#'
#' @return A \code{\linkS4class{SummarizedExperiment}} object with normalized assay names.
#'
#' @importFrom Biobase ExpressionSet
#' @importFrom SummarizedExperiment makeSummarizedExperimentFromExpressionSet assays
#' @importFrom methods is
#' @noRd
.convertExpressionSetToSE <- function(eset) {
  # 1. Validation using S4 method check
  if (!methods::is(eset, "ExpressionSet")) {
    stop("Input must be an object of class 'ExpressionSet'.")
  }

  # 2. Conversion using Bioconductor standard
  # This preserves phenoData (as colData) and featureData (as rowData)
  se <- SummarizedExperiment::makeSummarizedExperimentFromExpressionSet(eset)

  # 3. Standardise assay name to 'raw_counts'
  if ("exprs" %in% names(SummarizedExperiment::assays(se))) {
    # If there's only one assay and it's not named 'exprs', renames it
    names(SummarizedExperiment::assays(se))[names(SummarizedExperiment::assays(se)) == "exprs"] <- "raw_counts"
  }

  return(se)
}

#' Internal helper to retrieve and process Gemma datasets
#'
#' @param geo_accession Character string. A GEO Series accession (eg, "GSE34404").
#'
#' @return A \code{\linkS4class{SummarizedExperiment}} object with a
#'   standardised 'Condition' column in \code{colData}.
#'
#' @importFrom SummarizedExperiment colData
#' @importFrom methods is
#' @note This function requires the \code{gemma.R} package to interact with
#'   the Gemma API.
#' @noRd
.readGEMMAToSE <- function(geo_accession) {

  # Dependency Check
  if (!requireNamespace("gemma.R", quietly = TRUE)) {
    stop("The 'gemma.R' package is required. Please install it using BiocManager::install('gemma.R').")
  }

  message(paste("Checking for", geo_accession, "in Gemma..."))

  # 1. Get Dataset Info (Metadata only)
  datasets <- gemma.R::get_datasets(query = geo_accession)

  if (nrow(datasets) == 0) {
    stop(paste0("Error: Dataset ", geo_accession, " not found in Gemma. Please use file input."))
  }

  # 2. Use the experiment.ID (integer) for robust fetching
  gemma_id <- datasets$experiment.ID[1]
  gemma_short_name <- datasets$experiment.shortName[1]

  message(paste("Found dataset:", gemma_short_name, "(ID:", geo_accession, ")"))
  message("Downloading curated SummarizedExperiment object...")

  # 3. Fetch SE Object
  se_list <- tryCatch({
    gemma.R::get_dataset_object(
      datasets = gemma_id,
      type = "se",
      memoised = TRUE
    )
  }, error = function(e) {
    stop(paste("Gemma API Error:", e$message,
               "\nACTION: Try the file input method."))
  })

  # Handle Empty Returns
  if (length(se_list) == 0) {
    stop("Error: Gemma returned no expression object. You must use the file input method.")
  }

  se <- se_list[[1]]

  # 4. Enforce Standard: Condition Logic
  pd <- SummarizedExperiment::colData(se)

  # Identify grouping columns (atomic vectors that are not unique IDs)
  is_atomic_col <- vapply(pd, function(x) is.atomic(x) || is.factor(x), logical(1))
  candidate_cols <- colnames(pd)[is_atomic_col]

  final_factors <- Filter(function(col) {
    # Exclude technical/ID columns by name (minimal exclusions)
    if (col %in% c("name", "externalDatabase", "databaseID")) return(FALSE)

    vals <- pd[[col]]
    n_unique <- length(unique(vals))
    n_total <- nrow(pd)

    # Keep if it groups samples (has >1 group AND fewer groups than samples)
    return(n_unique > 1 && n_unique < n_total)
  }, candidate_cols)

  # 5. Create Condition Factor
  if (length(final_factors) > 0) {
    # Combine factors into "FactorA_FactorB"
    vals <- apply(pd[, final_factors, drop=FALSE], 1, function(x) {
      paste(na.omit(x), collapse="_")
    })
    SummarizedExperiment::colData(se)$Condition <- factor(vals)
    message(paste("Standardized 'Condition' created from factors:", paste(final_factors, collapse=", ")))
  } else {
    warning("No grouping factors found. Setting Condition to 'All_Samples'.")
    SummarizedExperiment::colData(se)$Condition <- factor(rep("All_Samples", nrow(pd)))
  }

  return(se)
}
