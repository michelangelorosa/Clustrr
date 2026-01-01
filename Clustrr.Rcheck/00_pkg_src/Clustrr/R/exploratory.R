# ==============================================================================
# MODULE: Exploratory Analysis
# Purpose: Visualize data distribution, detect outliers, and check structure.
# ==============================================================================

#' Plot Data Distribution (QC)
#'
#' Visualizes the global distribution of expression values across all samples.
#' This is the primary sanity check for normalisation performance.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param assay_name Character string. The assay to plot. Defaults to \code{"norm_counts"}.
#' @param type Character string. Plot type: \code{"density"} or \code{"boxplot"}.
#'   Default is \code{"density"}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#' library(ggplot2)
#'
#' # Generate synthetic log-expression data (500 genes x 6 samples)
#' # We use rnorm to simulate normalised log-values
#' mat <- matrix(rnorm(3000, mean = 6, sd = 2), nrow = 500, ncol = 6)
#' colnames(mat) <- paste0("Sample_", 1:6)
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat))
#'
#' # 2. Plot Density (Default)
#' # Useful for checking if all samples follow a similar distribution curve
#' p_dens <- plotDataDistribution(se, type = "density")
#' print(p_dens)
#'
#' # 3. Plot Boxplot
#' # Useful for detecting outliers or median shifts between samples
#' p_box <- plotDataDistribution(se, type = "boxplot")
#' print(p_box)
#'
#' @importFrom SummarizedExperiment assay assays
#' @importFrom ggplot2 ggplot aes geom_density geom_boxplot theme_bw labs theme element_text
#' @export
plotDataDistribution <- function(se, assay_name = "norm_counts", type = c("density", "boxplot")) {

  # 1. Validation
  type <- match.arg(type)
  if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", assay_name))
  }

  # 2. Prepare Data
  mat <- SummarizedExperiment::assay(se, assay_name)

  # Using base R
  df_long <- data.frame(
    Expression = as.vector(mat),
    SampleID = rep(colnames(mat), each = nrow(mat))
  )

  # 3. Plotting
  if (type == "density") {
    p <- ggplot2::ggplot(df_long, ggplot2::aes(x = Expression, color = SampleID)) +
      ggplot2::geom_density(alpha = 0.1, linewidth = 0.8) +
      ggplot2::theme_bw() +
      ggplot2::labs(title = paste("Density Distribution:", assay_name),
                    x = "Expression Value",
                    y = "Density")
  } else {
    p <- ggplot2::ggplot(df_long, ggplot2::aes(x = SampleID, y = Expression, fill = SampleID)) +
      ggplot2::geom_boxplot() +
      ggplot2::theme_bw() +
      ggplot2::labs(title = paste("Boxplot Distribution:", assay_name),
                    y = "Expression Value") +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }

  return(p)
}

#' Run Principal Component Analysis (PCA)
#'
#' Performs PCA on the most variable genes and stores the results in the object's metadata.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param n_top Integer. Number of top variable genes to use for PCA. Default is 500.
#' @param assay_name Character string. Assay to use. Default is \code{"norm_counts"}.
#'
#' @return The \code{se} object with PCA results (coordinates and variance explained)
#'   stored in \code{metadata(se)$PCA}.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Generate a matrix (1000 genes x 10 samples)
#' # We add specific variance to the first 50 genes to simulate biological signal
#' mat <- matrix(rnorm(1000 * 10), nrow = 1000, ncol = 10)
#' mat[1:50, 1:5] <- mat[1:50, 1:5] + 2 # Shift means for first 5 samples
#'
#' rownames(mat) <- paste0("Gene", 1:1000)
#' colnames(mat) <- paste0("Sample", 1:10)
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat))
#'
#' # 2. Run PCA using the top 100 most variable genes
#' se_pca <- runPCA(se, n_top = 100, assay_name = "norm_counts")
#'
#' # 3. Access Results
#' pca_results <- metadata(se_pca)$PCA
#'
#' # View Principal Component coordinates (for plotting)
#' head(pca_results$coords)
#'
#' # Check variance/standard deviation
#' print(pca_results$sdev)
#'
#' # Check how many genes were actually used
#' print(pca_results$n_top_genes)
#'
#' @importFrom SummarizedExperiment assay assays
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom stats prcomp var rnorm
#' @export
runPCA <- function(se, n_top = 500, assay_name = "norm_counts") {

  if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", assay_name))
  }

  mat <- SummarizedExperiment::assay(se, assay_name)

  # 1. Calculate Variance
  gene_vars <- apply(mat, 1, stats::var, na.rm = TRUE)

  # 2. Filter: Only keep genes with non-zero variance
  # This prevents 'svd' errors on dummy test data
  valid_genes_idx <- which(gene_vars > 1e-8)

  if (length(valid_genes_idx) < 2) {
    # Fallback: If data is constant (e.g. testing), add tiny noise to allow PCA to run
    message("Warning: Low variance detected (dummy data?). Adding noise for PCA stability.")
    mat <- mat + matrix(rnorm(length(mat), 0, 0.001), nrow=nrow(mat))
    gene_vars <- apply(mat, 1, stats::var, na.rm = TRUE)
    valid_genes_idx <- 1:nrow(mat)
  }

  # 3. Select Top Genes
  # Ensure we don't ask for more genes than we have valid ones
  n_top <- min(n_top, length(valid_genes_idx))

  # Sort by variance
  sorted_idx <- order(gene_vars[valid_genes_idx], decreasing = TRUE)
  top_idx <- valid_genes_idx[sorted_idx[1:n_top]]

  mat_sub <- mat[top_idx, , drop = FALSE]

  # 4. Run PCA
  # Transpose: Samples as rows
  pca_res <- stats::prcomp(t(mat_sub), center = TRUE, scale. = TRUE)

  # Store results
  meta <- S4Vectors::metadata(se)
  meta$PCA <- list(
    coords = as.data.frame(pca_res$x),
    sdev = pca_res$sdev,
    rotation = pca_res$rotation,
    n_top_genes = n_top,
    date = Sys.time()
  )
  S4Vectors::metadata(se) <- meta

  return(se)
}

#' Plot PCA Results
#'
#' Plots the first two principal components. Automatically runs \code{runPCA} if
#' results are not found in the object's metadata.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param color_by Optional; character string. Name of a column in
#'   \code{colData(se)} to color points.
#' @param shape_by Optional; character string. Name of a column in
#'   \code{colData(se)} for point shape.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment with metadata
#' library(SummarizedExperiment)
#' library(ggplot2)
#'
#' # Generate random count matrix
#' counts <- matrix(rnorm(5000), nrow = 500, ncol = 10)
#' colnames(counts) <- paste0("S", 1:10)
#'
#' # Create sample metadata (e.g., Treatment groups and Batches)
#' col_data <- data.frame(
#'   Treatment = rep(c("Control", "Treated"), each = 5),
#'   Batch = rep(c("A", "B"), 5),
#'   row.names = colnames(counts)
#' )
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = counts),
#'                            colData = col_data)
#'
#' # 2. Basic Plot (Auto-runs PCA if missing)
#' # Since we haven't run runPCA() yet, this will trigger the message:
#' # "PCA data not found. Running runPCA() with defaults..."
#' p_basic <- plotClustrrPCA(se)
#' print(p_basic)
#'
#' # 3. Plot with Aesthetics
#' # Color by Treatment and Shape by Batch
#' p_aes <- plotClustrrPCA(se, color_by = "Treatment", shape_by = "Batch")
#' print(p_aes)
#'
#' @import ggplot2
#' @importFrom SummarizedExperiment colData
#' @importFrom S4Vectors metadata
#' @importFrom methods is
#' @export
plotClustrrPCA <- function(se, color_by = NULL, shape_by = NULL) {

  # 1. Retrieve PCA Data
  if (is.null(S4Vectors::metadata(se)$PCA)) {
    message("PCA data not found. Running runPCA() with defaults...")
    # NOTE: Ensure runPCA is available in the namespace
    se <- runPCA(se)
  }

  pca_coords <- S4Vectors::metadata(se)$PCA$coords

  # 2. Merge with Metadata for Plotting
  plot_data <- cbind(pca_coords, as.data.frame(SummarizedExperiment::colData(se)))

  # Calculate % Variance for axis labels
  sdev <- S4Vectors::metadata(se)$PCA$sdev
  var_explained <- round((sdev^2 / sum(sdev^2)) * 100, 1)

  # 3. Build Plot
  # Note: Use .data to avoid R CMD check notes about visible binding
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$PC1, y = .data$PC2)) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Principal Component Analysis",
      x = sprintf("PC1 (%s%% Variance)", var_explained[1]),
      y = sprintf("PC2 (%s%% Variance)", var_explained[2])
    )

  # Use dynamic mapping manually to avoid aes_string (deprecated) issues
  # We construct the aesthetic mapping list conditionally
  mapping_list <- list()
  if (!is.null(color_by)) mapping_list$colour <- .data[[color_by]]
  if (!is.null(shape_by)) mapping_list$shape <- .data[[shape_by]]

  # Apply geom_point with the constructed mapping
  if (length(mapping_list) > 0) {
    p <- p + ggplot2::geom_point(ggplot2::aes(!!!mapping_list), size = 3)
  } else {
    p <- p + ggplot2::geom_point(size = 3)
  }

  # Fix legend labels
  if (!is.null(color_by)) p <- p + ggplot2::labs(color = color_by)
  if (!is.null(shape_by)) p <- p + ggplot2::labs(shape = shape_by)

  return(p)
}

#' Detect Outlier Samples (PCA-based)
#'
#' Identifies outlier samples based on their Euclidean distance from the
#' centroid in the first two Principal Components.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param sd_threshold Numeric. Number of standard deviations away from the
#'   mean distance to consider a sample an outlier. Default is 3.
#'
#' @return A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object with a new
#'   column \code{IsOutlier} added to \code{colData(se)}.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Generate normal data (1000 genes x 20 samples)
#' mat <- matrix(rnorm(20000), nrow = 1000, ncol = 20)
#' colnames(mat) <- paste0("Sample", 1:20)
#'
#' # 2. Introduce an ARTIFICIAL OUTLIER
#' # Multiply the first sample by 5 to push it far away in PCA space
#' mat[, 1] <- mat[, 1] * 5
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat))
#'
#' # 3. Detect Outliers
#' # This calculates PCA (if missing) and checks distances
#' se <- detectOutlierSamples(se, sd_threshold = 2.5)
#'
#' # 4. Check Results in colData
#' cd <- colData(se)
#'
#' # View the outlier status
#' print(cd[, c("IsOutlier", "PCA_Distance")])
#'
#' # Which specific sample is the outlier? (Should be Sample1)
#' rownames(cd)[cd$IsOutlier]
#'
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom SummarizedExperiment colData colData<-
#' @importFrom stats sd
#' @export
detectOutlierSamples <- function(se, sd_threshold = 3) {

  # Ensure PCA is run
  if (is.null(S4Vectors::metadata(se)$PCA)) {
    se <- runPCA(se)
  }

  coords <- S4Vectors::metadata(se)$PCA$coords[, 1:2]
  centroid <- colMeans(coords)

  # Calculate distance
  dists <- apply(coords, 1, function(x) sqrt(sum((x - centroid)^2)))

  limit <- mean(dists) + (sd_threshold * stats::sd(dists))

  # Identify outliers
  is_outlier <- dists > limit

  # WRITE TO OBJECT
  SummarizedExperiment::colData(se)$IsOutlier <- is_outlier
  SummarizedExperiment::colData(se)$PCA_Distance <- dists

  # Warn if found
  if (any(is_outlier)) {
    warning(paste("Potential outliers detected:",
                  paste(rownames(coords)[is_outlier], collapse = ", ")))
  } else {
    message("No outliers detected based on PCA distance.")
  }

  return(se)
}


#' Plot Exploratory Heatmap
#'
#' Visualises a heatmap of the top variable genes using row-standardised values.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param n_genes Integer. Number of most variable genes to plot. Default is 500.
#' @param assay_name Character string. Assay to use for expression values.
#'   Defaults to \code{"norm_counts"}.
#' @param annotation_col Character string. Column name in \code{colData(se)}
#'   to use for column (sample) annotations.
#'
#' @return A \code{\link[pheatmap]{pheatmap}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Generate matrix (100 genes x 10 samples)
#' mat <- matrix(rnorm(1000), nrow = 100, ncol = 10)
#' rownames(mat) <- paste0("Gene", 1:100)
#' colnames(mat) <- paste0("Sample", 1:10)
#'
#' # Add some structure: Genes 1-20 are higher in first 5 samples
#' mat[1:20, 1:5] <- mat[1:20, 1:5] + 3
#'
#' # Create Metadata
#' col_data <- data.frame(
#'   Group = rep(c("A", "B"), each = 5),
#'   row.names = colnames(mat)
#' )
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat),
#'                            colData = col_data)
#'
#' # 2. Basic Heatmap (Top 50 variable genes)
#' # Note: With 50 genes, row names are shown automatically
#' ph <- plotExploratoryHeatmap(se, n_genes = 50)
#'
#' # 3. Heatmap with Annotation Bar
#' # We colour the columns by the "Group" variable in colData
#' ph_annot <- plotExploratoryHeatmap(se, n_genes = 50, annotation_col = "Group")
#'
#' @importFrom SummarizedExperiment assay colData assays
#' @importFrom pheatmap pheatmap
#' @importFrom stats var
#' @export
plotExploratoryHeatmap <- function(se, n_genes = 500, annotation_col = NULL, assay_name = "norm_counts") {

  # 1. Validation
  if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", assay_name))
  }

  mat <- SummarizedExperiment::assay(se, assay_name)

  # 2. Select Top Variable Genes (using rowVars is safer)
  gene_vars <- apply(mat, 1, stats::var, na.rm = TRUE)
  # Handle cases with fewer genes than n_genes
  n_genes <- min(n_genes, nrow(mat))
  top_indices <- order(gene_vars, decreasing = TRUE)[1:n_genes]
  mat_sub <- mat[top_indices, , drop = FALSE]

  # 3. Setup Annotations
  annot_df <- NULL # pheatmap prefers NULL over NA for no annotation
  if (!is.null(annotation_col)) {
    if (annotation_col %in% colnames(SummarizedExperiment::colData(se))) {
      annot_df <- as.data.frame(SummarizedExperiment::colData(se)[, annotation_col, drop = FALSE])
    } else {
      warning(sprintf("Annotation column '%s' not found in colData.", annotation_col))
    }
  }

  # 4. Draw and Return
  ph <- pheatmap::pheatmap(
    mat_sub,
    scale = "row",
    show_rownames = (n_genes <= 50), # Helpful logic: show names if few genes
    show_colnames = TRUE,
    annotation_col = annot_df,
    main = paste("Top", n_genes, "Variable Genes (Row-scaled)"),
    silent = FALSE
  )

  return(invisible(ph))
}
