#' Normalise Gene Expression Data
#'
#' This function performs normalisation and optional log-transformation on a
#' \code{\link[SummarizedExperiment]{SummarizedExperiment}} object. It supports
#' standard RNA-seq methods (TMM, CPM, DESeq2) and microarray-style methods
#' (Quantile), storing the results in a new assay slot.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#'   Expected to contain an assay named \code{"raw_counts"} (or specified by \code{target_assay}).
#' @param method Character string. The normalisation method to use.
#'   Options:
#'   \itemize{
#'     \item \code{"TMM"}: Trimmed Mean of M-values (edgeR). Ideal for RNA-seq DE analysis.
#'     \item \code{"CPM"}: Counts Per Million. Standardises for library depth.
#'     \item \code{"DESeq2"}: Median Ratio method. Robust for samples with few replicates.
#'     \item \code{"Quantile"}: Quantile normalisation (limma). Standard for microarrays.
#'     \item \code{"None"}: No normalisation; only applies log-transformation if \code{log = TRUE}.
#'   }
#'   Default is \code{"TMM"}.
#' @param log Logical. If \code{TRUE}, a log2 transformation is applied.
#'   For \code{"Quantile"}, this occurs before normalisation; for others, it occurs after.
#' @param pseudocount Numeric. Value added before log-transformation to
#'   handle zeros. Default is \code{1}.
#' @param target_assay Character string. The name of the input assay to use.
#'   Defaults to \code{"raw_counts"}.
#'
#' @return A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object with:
#'   \itemize{
#'     \item A new assay named \code{"norm_counts"}.
#'     \item Method metadata stored in \code{metadata(se)$normalisation_info}.
#'   }
#'
#' @family pipeline
#' @importFrom SummarizedExperiment assays assay assay<- assayNames assays<-
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom methods is
#'
#' @export
normaliseData <- function(se,
                          method = c("TMM", "CPM", "DESeq2", "Quantile", "None"),
                          log = TRUE,
                          pseudocount = 1,
                          target_assay = "raw_counts") {

  # 1. Input Validation
  if (!methods::is(se, "SummarizedExperiment")) {
    stop("Input 'se' must be a SummarizedExperiment object.")
  }
  method <- match.arg(method)

  if (!target_assay %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", target_assay))
  }

  # Extract Matrix
  raw_mat <- SummarizedExperiment::assay(se, target_assay)

  # --- SAFETY CHECK: ROBUSTNESS ---

  # A. Handle NAs (Smart Imputation)
  if (any(is.na(raw_mat))) {
    n_na <- sum(is.na(raw_mat))

    # Calculate minimum value to use for imputation
    # This works for both Counts (min=0) and Log Data (min > 0)
    impute_val <- min(raw_mat, na.rm = TRUE)

    warning(sprintf("Found %d NA values. Imputing with dataset minimum (%.2f) to preserve distribution.", n_na, impute_val))

    raw_mat[is.na(raw_mat)] <- impute_val

    # Update the SE object immediately
    SummarizedExperiment::assay(se, target_assay) <- raw_mat
  }

  # B. Handle Negative Values
  if (any(raw_mat < 0)) {
    stop("Input matrix contains negative values. Normalisation expects raw, non-negative counts/intensities.")
  }

  # C. Handle Empty Samples (Zero total counts)
  lib_sizes <- colSums(raw_mat)
  if (any(lib_sizes == 0)) {
    bad_idx <- which(lib_sizes == 0)
    bad_samples <- colnames(se)[bad_idx]

    warning("The following samples have 0 total counts and will be DROPPED: ",
            paste(head(bad_samples, 5), collapse = ", "))

    # Remove bad columns from SE and the working matrix
    se <- se[, -bad_idx]
    raw_mat <- raw_mat[, -bad_idx]

    if (ncol(se) == 0) stop("All samples were empty. Cannot proceed.")
  }

  # --------------------------------

  message(sprintf("Running normalisation: Method = %s on %d samples", method, ncol(se)))

  # 2. Logic Split: Transform FIRST or AFTER?

  if (method == "Quantile") {
    # Path A: Microarray Style
    message(sprintf("Quantile selected: Applying Log2(x + %s) BEFORE normalisation...", pseudocount))
    log_mat <- log2(raw_mat + pseudocount)
    norm_mat <- .normQuantile(log_mat)
    if (!log) {
      message("Reversing Log2 transformation (returning linear scale)...")
      norm_mat <- (2^norm_mat) - pseudocount
    }
  } else {
    # Path B: RNA-Seq Style
    norm_mat <- switch(method,
                       "TMM"    = .normTMM(raw_mat),
                       "CPM"    = .normCPM(raw_mat),
                       "DESeq2" = .normDESeq2(raw_mat),
                       "None"   = raw_mat
    )
    if (log) {
      message(sprintf("Applying Log2 transformation (pseudocount = %s)...", pseudocount))
      norm_mat <- log2(norm_mat + pseudocount)
    }
  }

  # 3. Store Result (FIXED: Use withDimnames=FALSE)
  # This prevents the S4 validity error when attributes don't match exactly
  SummarizedExperiment::assay(se, "norm_counts", withDimnames=FALSE) <- norm_mat

  # 4. FIX: Ensure Assays are Ordered Correctly for Tests
  # Ensure "norm_counts" is at the end of the list
  current_names <- SummarizedExperiment::assayNames(se)
  other_assays <- setdiff(current_names, "norm_counts")
  ordered_names <- c(other_assays, "norm_counts")

  # Reorder assays
  SummarizedExperiment::assays(se) <- SummarizedExperiment::assays(se)[ordered_names]

  # 5. Update Metadata
  param_list <- list(
    method = method,
    log_transformed = log,
    pseudocount = pseudocount,
    date_processed = Sys.time()
  )

  meta_data <- S4Vectors::metadata(se)
  meta_data$normalisation_info <- param_list
  S4Vectors::metadata(se) <- meta_data

  return(se)
}

#############################################################
# --- Private Helper Functions for Normalisation Methods ---#
#############################################################

#' Wrapper for edgeR TMM Normalisation
#' @importFrom edgeR DGEList calcNormFactors cpm
#' @noRd
.normTMM <- function(mat) {
  # Create edgeR
  lib_sizes <- colSums(mat, na.rm = TRUE)
  if (any(lib_sizes == 0)) {
    stop(paste("The following samples have zero counts and cannot be TMM-normalised:",
               paste(colnames(mat)[lib_sizes == 0], collapse = ", ")))
  }

  dge <- edgeR::DGEList(counts = mat)

  # Calculate TMM factors (robust to outliers/composition)
  dge <- edgeR::calcNormFactors(dge, method = "TMM")

  # Return normalized CPM (Counts Per Million scaled by TMM)
  # This returns the matrix on the same scale as inputs but normalized
  norm_counts <- edgeR::cpm(dge, normalized.lib.sizes = TRUE)

  return(norm_counts)
}

#' Wrapper for Simple CPM
#' @importFrom edgeR cpm
#' @noRd
.normCPM <- function(mat) {
  # Check for empty samples to avoid NaN results
  if (any(colSums(mat, na.rm = TRUE) == 0)) {
    warning("Some samples have zero total counts. CPM will result in NaN for these columns.")
  }

  # Return linear CPM
  # normalized.lib.sizes = FALSE ensures we only scale by library depth
  return(edgeR::cpm(mat, normalized.lib.sizes = FALSE, log = FALSE))
}


#' Wrapper for DESeq2 Median of Ratios
#' @importFrom DESeq2 estimateSizeFactorsForMatrix
#' @noRd
.normDESeq2 <- function(mat) {
  # 1. Calculate Size Factors
  sf <- tryCatch({
    DESeq2::estimateSizeFactorsForMatrix(mat)
  }, error = function(e) {
    stop("DESeq2 Size Factor estimation failed. This often happens if all genes have at least one zero.")
  })

  # 2. Check for zero or non-finite size factors
  if (any(sf == 0 | !is.finite(sf))) {
    stop("Non-positive or non-finite size factors detected in DESeq2 normalization.")
  }

  # 3. Divide counts by size factors using sweep
  # MARGIN = 2 applies the division across columns (samples)
  norm_mat <- sweep(mat, 2, sf, "/")

  return(norm_mat)
}

#' Wrapper for Quantile Normalisation
#' @importFrom limma normalizeQuantiles
#' @noRd
.normQuantile <- function(mat) {
  # 1. Check if limma is available
  if (!requireNamespace("limma", quietly = TRUE)) {
    stop("Package 'limma' is required for Quantile normalisation.")
  }

  # 2. Perform normalisation
  norm_mat <- limma::normalizeQuantiles(mat)

  # 3. Ensure names are preserved
  rownames(norm_mat) <- rownames(mat)
  colnames(norm_mat) <- colnames(mat)

  return(norm_mat)
}
