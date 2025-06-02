#' Load gene expression data from common formats
#'
#' @description
#' Reads CSV/TSV files, Bioconductor's `ExpressionSet`, and `SummarizedExperiment` objects.
#' For CSV/TSV files, the first column is assumed to contain gene identifiers.
#'
#' @param input A file path (character) or existing object (`ExpressionSet`/`SummarizedExperiment`)
#'
#' @return A `SummarizedExperiment` object. Expression values are stored in the `"counts"` assay.
#'
#' @export
#'
#' @examples
#' # Example CSV file
#' csv_file <- tempfile(fileext = ".csv")
#' write.csv(
#'   data.frame(
#'     gene = c("TP53", "BRCA1"),
#'     sample1 = c(10.5, 5.2),
#'     sample2 = c(8.3, 6.7)
#'   ),
#'   file = csv_file,
#'   row.names = FALSE
#' )
#'
#' # Load CSV
#' se <- load_expression_data(csv_file)
#' se
#'
#' # Example ExpressionSet
#' eset <- Biobase::ExpressionSet(
#'   matrix(rnorm(20), nrow = 2, dimnames = list(c("Gene1", "Gene2"), paste0("Sample", 1:10))),
#'   annotation = "Example"
#' )
#' se_from_eset <- load_expression_data(eset)
#' se_from_eset
#'
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom Biobase ExpressionSet
#' @importFrom readr read_delim
#' @importFrom tools file_ext
#' @importFrom methods is as
load_expression_data <- function(input) {
  # Handle file paths
  if (is.character(input) && file.exists(input)) {
    ext <- tools::file_ext(input)

    # Read CSV/TSV
    if (ext %in% c("csv", "txt", "tsv")) {
      df <- readr::read_delim(
        file = input,
        delim = ifelse(ext == "tsv", "\t", ","),
        show_col_types = FALSE
      )

      # Validate structure
      if (ncol(df) < 2) {
        stop("CSV/TSV must contain at least 2 columns (gene identifiers + samples)")
      }

      # Extract gene names and expression matrix
      gene_col <- 1
      gene_names <- df[[gene_col]]

      # Check for duplicates
      if (any(duplicated(gene_names))) {
        stop("Duplicate gene identifiers found in first column")
      }

      expr_mat <- as.matrix(df[, -gene_col])
      rownames(expr_mat) <- gene_names

      # Check for non-numeric values
      if (!is.numeric(expr_mat)) {
        stop("Non-numeric values detected in expression matrix columns")
      }

      return(SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = expr_mat)
      ))
    }

    # Read R objects
    if (ext %in% c("rds", "rda", "RData")) {
      obj <- readRDS(input)
      return(load_expression_data(obj))
    }

    stop("Unsupported file extension: ", ext)
  }

  # Handle existing objects
  if (methods::is(input, "SummarizedExperiment")) {
    return(input)
  }

  if (methods::is(input, "ExpressionSet")) {
    # Validate ExpressionSet
    if (is.null(Biobase::featureNames(input))) {
      stop("ExpressionSet must have non-null featureNames (gene identifiers)")
    }

    return(methods::as(input, "SummarizedExperiment"))
  }

  stop(
    "Unsupported input type. ",
    "Expected: character (file path), ExpressionSet, or SummarizedExperiment. ",
    "Got: ", class(input)[1]
  )
}
