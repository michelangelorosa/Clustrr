#' Generate Test Data Objects for Gene Expression Analysis
#'
#' Creates various gene expression data objects (both valid and invalid) for testing
#' data import and validation functions. Includes CSV files, ExpressionSets, and
#' SummarizedExperiment objects with different types of issues.
#'
#' @param dir_path Directory where to save CSV test files (default: tempdir())
#' @param n_genes Number of genes to simulate (default: 100)
#' @param n_samples Number of samples to simulate (default: 10)
#' @param seed Random seed for reproducibility (default: 123)
#'
#' @return A list containing:
#'   - valid_csv: Path to valid CSV file
#'   - invalid_csv_non_numeric: Path to CSV with non-numeric values
#'   - invalid_csv_no_rownames: Path to CSV without row names
#'   - valid_eset: Valid ExpressionSet object
#'   - invalid_eset: ExpressionSet with issues
#'   - valid_se: Valid SummarizedExperiment
#'   - invalid_se: SummarizedExperiment with issues
#'
#' @export
#'
#' @examples
#' test_data <- generate_test_data()
#' names(test_data)
generate_test_data <- function(dir_path = tempdir(), n_genes = 100, n_samples = 10, seed = 123) {
  set.seed(seed)
  
  # Create basic expression matrix
  gene_ids <- paste0("gene_", seq_len(n_genes))
  sample_ids <- paste0("sample_", seq_len(n_samples))
  
  # Create valid expression matrix
  valid_mat <- matrix(
    rnorm(n_genes * n_samples, mean = 10, sd = 2),
    nrow = n_genes,
    ncol = n_samples,
    dimnames = list(gene_ids, sample_ids)
  )
  
  # Create sample metadata
  sample_meta <- data.frame(
    group = rep(c("control", "treatment"), each = n_samples/2),
    batch = rep(1:2, times = n_samples/2),
    row.names = sample_ids
  )
  
  # Create gene metadata
  gene_meta <- data.frame(
    chromosome = sample(paste0("chr", 1:5), n_genes, replace = TRUE),
    biotype = sample(c("protein_coding", "lncRNA", "pseudogene"), n_genes, replace = TRUE),
    row.names = gene_ids
  )
  
  # Create test CSV files ------------------------------------------------------
  
  ## Valid CSV
  valid_csv_path <- file.path(dir_path, "valid_expression.csv")
  write.csv(valid_mat, file = valid_csv_path)
  
  ## CSV with non-numeric values
  invalid_mat_non_numeric <- valid_mat
  invalid_mat_non_numeric[1:5, 1:2] <- "text_value"
  invalid_csv_non_numeric_path <- file.path(dir_path, "invalid_non_numeric.csv")
  write.csv(invalid_mat_non_numeric, file = invalid_csv_non_numeric_path)
  
  ## CSV without row names
  invalid_mat_no_rownames <- valid_mat
  rownames(invalid_mat_no_rownames) <- NULL
  invalid_csv_no_rownames_path <- file.path(dir_path, "invalid_no_rownames.csv")
  write.csv(invalid_mat_no_rownames, file = invalid_csv_no_rownames_path)
  
  # Create Bioconductor objects ------------------------------------------------
  
  ## Valid ExpressionSet
  valid_eset <- Biobase::ExpressionSet(
    assayData = valid_mat,
    phenoData = Biobase::AnnotatedDataFrame(sample_meta),
    featureData = Biobase::AnnotatedDataFrame(gene_meta)
  )
  
  ## Invalid ExpressionSet (no feature names)
  invalid_eset <- valid_eset
  rownames(Biobase::exprs(invalid_eset)) <- NULL
  
  ## Valid SummarizedExperiment
  valid_se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = valid_mat),
    colData = sample_meta,
    rowData = gene_meta
  )
  
  # Invalid SummarizedExperiment (non-numeric assay, ignore dimnames mismatch)
  invalid_se <- valid_se
  SummarizedExperiment::assay(invalid_se, withDimnames = FALSE) <- matrix(
    sample(c("a", "b", "c"), n_genes * n_samples, replace = TRUE),
    nrow = n_genes,
    ncol = n_samples
  )
  
  # Return all test objects ----------------------------------------------------
  list(
    valid_csv = valid_csv_path,
    invalid_csv_non_numeric = invalid_csv_non_numeric_path,
    invalid_csv_no_rownames = invalid_csv_no_rownames_path,
    valid_eset = valid_eset,
    invalid_eset = invalid_eset,
    valid_se = valid_se,
    invalid_se = invalid_se
  )
}

#' Generate Minimal Test Data for Quick Checks
#'
#' Creates a small set of test data objects (valid only) for quick validation.
#'
#' @inheritParams generate_test_data
#' @return List with valid_csv, valid_eset, and valid_se
#' @export
#'
#' @examples
#' quick_test_data <- generate_minimal_test_data()
generate_minimal_test_data <- function(dir_path = tempdir(), seed = 123) {
  set.seed(seed)
  
  # Tiny dataset (5 genes, 3 samples)
  gene_ids <- paste0("gene_", 1:5)
  sample_ids <- paste0("sample_", 1:3)
  
  valid_mat <- matrix(
    rnorm(15, mean = 10, sd = 2),
    nrow = 5,
    ncol = 3,
    dimnames = list(gene_ids, sample_ids)
  )
  
  # Valid CSV
  valid_csv_path <- file.path(dir_path, "minimal_valid.csv")
  write.csv(valid_mat, file = valid_csv_path)
  
  # Valid ExpressionSet
  valid_eset <- Biobase::ExpressionSet(assayData = valid_mat)
  
  valid_se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = valid_mat)
  )
  
  list(
    valid_csv = valid_csv_path,
    valid_eset = valid_eset,
    valid_se = valid_se
  )
}