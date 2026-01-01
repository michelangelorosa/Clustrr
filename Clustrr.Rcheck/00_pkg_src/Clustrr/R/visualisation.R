# ==============================================================================
# MODULE: Visualization
# Purpose: Generate publication-ready plots for clustering and distribution.
# ==============================================================================
# Solve "no visible binding for global variable" notes
if(getRversion() >= "2.15.1")  utils::globalVariables(c("Expression", "SampleID", "logFC", "pval", "Status", "Gene"))
#' Plot Clustered Heatmap
#'
#' Generates an annotated heatmap of gene expression. If clustering has been run,
#' rows are grouped by their assigned clusters. Otherwise, rows are clustered
#' hierarchically by default.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param n_genes Integer. Number of top variable genes to plot. Default 2000.
#' @param assay_name Character string. Assay to use. Default \code{"norm_counts"}.
#' @param show_rownames Logical. Whether to print gene names. Default \code{FALSE}.
#' @param annotation_col Character string. Column in \code{colData(se)} to annotate samples.
#'
#' @return A \code{\link[pheatmap]{pheatmap}} object invisibly.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Generate matrix (100 genes x 8 samples)
#' mat <- matrix(rnorm(800), nrow = 100, ncol = 8)
#' rownames(mat) <- paste0("Gene", 1:100)
#' colnames(mat) <- paste0("Sample", 1:8)
#'
#' # Create Metadata for samples
#' col_data <- data.frame(Condition = rep(c("Ctrl", "Treat"), 4),
#'                        row.names = colnames(mat))
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat),
#'                            colData = col_data)
#'
#' # 2. Scenario A: No clustering performed yet
#' # The function will default to hierarchical clustering of rows
#' plotClusterHeatmap(se, n_genes = 50, annotation_col = "Condition")
#'
#' # 3. Scenario B: Clustering has been run
#' # Manually simulate clustering results in rowData
#' # Assign Genes 1-50 to "Cluster1" and 51-100 to "Cluster2"
#' clusters <- c(rep("Cluster1", 50), rep("Cluster2", 50))
#' rowData(se)$Cluster <- clusters
#'
#' # Now plot: The heatmap will explicitly group rows by these Cluster IDs
#' plotClusterHeatmap(se, n_genes = 100, annotation_col = "Condition")
#'
#' @importFrom SummarizedExperiment assay assays rowData colData
#' @importFrom pheatmap pheatmap
#' @importFrom stats var
#' @export
plotClusterHeatmap <- function(se, n_genes = 2000, assay_name = "norm_counts",
                               show_rownames = FALSE, annotation_col = NULL) {

  # 1. Validation & Data Extraction
  if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", assay_name))
  }

  mat <- SummarizedExperiment::assay(se, assay_name)
  rd <- SummarizedExperiment::rowData(se)

  # 2. Filtering: Use Clusters if available, otherwise just variance
  if ("Cluster" %in% colnames(rd)) {
    # Filter out noise/unclustered genes
    # Note: Ensure cluster column is not all NAs
    valid_genes <- rownames(rd)[!is.na(rd$Cluster) & rd$Cluster != "0"]

    if (length(valid_genes) == 0) {
      warning("Cluster column found but contains no valid clusters. Reverting to all genes.")
      cluster_annot <- NULL
    } else {
      mat <- mat[valid_genes, , drop = FALSE]
      cluster_annot <- rd[valid_genes, "Cluster", drop = FALSE]
    }
  } else {
    cluster_annot <- NULL
  }

  # 3. Subsampling (Top N Variable Genes)
  if (nrow(mat) > n_genes) {
    vars <- apply(mat, 1, stats::var)
    top_idx <- order(vars, decreasing = TRUE)[1:n_genes]
    mat <- mat[top_idx, , drop = FALSE]
    if (!is.null(cluster_annot)) {
      cluster_annot <- cluster_annot[top_idx, , drop = FALSE]
    }
  }

  # 4. Prepare Annotations
  # Row Annotation (Clusters)
  row_df <- NA
  if (!is.null(cluster_annot)) {
    row_df <- data.frame(Cluster = cluster_annot$Cluster)
    rownames(row_df) <- rownames(cluster_annot)
  }

  # Col Annotation (Sample Metadata)
  col_df <- NA
  if (!is.null(annotation_col) && annotation_col %in% colnames(SummarizedExperiment::colData(se))) {
    col_df <- as.data.frame(SummarizedExperiment::colData(se)[, annotation_col, drop = FALSE])
  }

  # 5. Ordering
  # If we have clusters, sort the matrix by cluster ID so the heatmap has blocks
  cluster_rows_bool <- TRUE
  if (!is.null(cluster_annot)) {
    ord <- order(row_df$Cluster)
    mat <- mat[ord, , drop = FALSE]
    cluster_rows_bool <- FALSE # Don't let pheatmap re-cluster rows, use our order
  }

  # 6. Draw
  pheatmap::pheatmap(
    mat,
    scale = "row",        # Z-score row-wise to see patterns
    cluster_rows = cluster_rows_bool,
    cluster_cols = TRUE,
    annotation_row = row_df,
    annotation_col = col_df,
    show_rownames = show_rownames,
    main = paste("Gene Expression Heatmap (Top", nrow(mat), "genes)")
  )
}

#' Plot Principal Component Analysis (PCA)
#'
#' Visualises sample structure using PCA. If PCA results are not already stored
#' in the object's metadata, they are calculated on-the-go using the 500
#' most variable genes.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param color_by Optional; character string. Column name in \code{colData(se)}
#'   to color points by.
#' @param shape_by Optional; character string. Column name in \code{colData(se)}
#'   for point shapes.
#' @param assay_name Character string. The assay to use if PCA needs to be
#'   calculated. Defaults to \code{"norm_counts"}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#' library(ggplot2)
#'
#' # Generate random count matrix (1000 genes x 10 samples)
#' mat <- matrix(rnorm(10000), nrow = 1000, ncol = 10)
#' colnames(mat) <- paste0("Sample", 1:10)
#' rownames(mat) <- paste0("Gene", 1:1000)
#'
#' # Create sample metadata (e.g., Condition and Batch)
#' col_data <- data.frame(
#'   Condition = rep(c("Control", "Treatment"), each = 5),
#'   Batch = rep(c("A", "B"), 5),
#'   row.names = colnames(mat)
#' )
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat),
#'                            colData = col_data)
#'
#' # 2. Basic PCA Plot (Calculated on-the-go)
#' # Since we haven't run a dedicated runPCA function, this calculates it internally
#' plotClustrrPCA(se)
#'
#' # 3. PCA with Metadata Styling
#' # Color by 'Condition' and Shape by 'Batch'
#' p <- plotClustrrPCA(se, color_by = "Condition", shape_by = "Batch")
#' print(p)
#'
#' @import ggplot2
#' @importFrom SummarizedExperiment colData assay assays
#' @importFrom S4Vectors metadata
#' @importFrom stats prcomp var
#' @importFrom rlang .data sym !!!
#' @export
plotClustrrPCA <- function(se, color_by = NULL, shape_by = NULL, assay_name = "norm_counts") {

  # 1. Retrieve or Calculate PCA
  if (is.null(S4Vectors::metadata(se)$PCA)) {
    message("Calculating PCA...")

    # Validation: Check assay exists if we need to calculate
    if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
      stop(sprintf("Assay '%s' not found for PCA calculation.", assay_name))
    }

    mat <- SummarizedExperiment::assay(se, assay_name)
    vars <- apply(mat, 1, stats::var)

    # Handle small datasets gracefully
    n_genes <- min(500, nrow(mat))
    if (n_genes < 2) stop("Not enough genes to perform PCA.")

    top_genes <- order(vars, decreasing = TRUE)[1:n_genes]

    pca_res <- stats::prcomp(t(mat[top_genes, ]), center = TRUE, scale. = TRUE)
    pca_coords <- as.data.frame(pca_res$x)
    var_explained <- round((pca_res$sdev^2 / sum(pca_res$sdev^2)) * 100, 1)
  } else {
    pca_coords <- S4Vectors::metadata(se)$PCA$coords
    sdev <- S4Vectors::metadata(se)$PCA$sdev
    var_explained <- round((sdev^2 / sum(sdev^2)) * 100, 1)
  }

  # 2. Merge with Metadata
  cd_df <- as.data.frame(SummarizedExperiment::colData(se))
  plot_data <- cbind(pca_coords, cd_df)
  # 3. Build Base Plot
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$PC1, y = .data$PC2)) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Sample PCA",
      x = sprintf("PC1 (%s%% Variance)", var_explained[1]),
      y = sprintf("PC2 (%s%% Variance)", var_explained[2])
    )

  # 4. Handle Dynamic Aesthetics Safely
  aes_args <- list()

  if (!is.null(color_by)) {
    if (!color_by %in% colnames(plot_data)) stop(sprintf("Column '%s' not found in colData.", color_by))
    aes_args$color <- rlang::sym(color_by)
  }

  if (!is.null(shape_by)) {
    if (!shape_by %in% colnames(plot_data)) stop(sprintf("Column '%s' not found in colData.", shape_by))
    aes_args$shape <- rlang::sym(shape_by)
  }

  # Apply geom_point with spliced arguments
  p <- p + ggplot2::geom_point(ggplot2::aes(!!!aes_args), size = 3, alpha = 0.8)

  return(p)
}

#' Plot Gene Dendrogram
#'
#' Visualises the hierarchical tree generated during gene clustering.
#' Note: This function re-calculates the tree based on current assay data
#' to ensure consistency with the \code{ward.D2} method.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#'   Must have hierarchical clustering info in metadata.
#' @param assay_name Character string. Assay to use for reconstruction.
#'   Defaults to \code{"norm_counts"}.
#'
#' @return Returns \code{NULL} invisibly. Draws a dendrogram to the active graphics device.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Generate matrix (100 genes x 5 samples)
#' mat <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' rownames(mat) <- paste0("Gene", 1:100)
#' colnames(mat) <- paste0("Sample", 1:5)
#'
#' # Create strong signal for clustering
#' # Genes 1-20 are high, Genes 21-40 are low
#' mat[1:20, ] <- mat[1:20, ] + 3
#' mat[21:40, ] <- mat[21:40, ] - 3
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat))
#'
#' # 2. Run Hierarchical Clustering FIRST
#' # This stores 'method="hierarchical"' and 'k=3' in metadata(se)
#' # Note: If you skip this, plotGeneDendrogram will fail.
#' se <- runClustering(se, method = "hierarchical", n_clusters = 3)
#'
#' # 3. Plot the Dendrogram
#' # The function reads 'k=3' from metadata and draws red boxes automatically
#' plotGeneDendrogram(se)
#'
#' @importFrom SummarizedExperiment assay assays
#' @importFrom S4Vectors metadata
#' @importFrom stats dist hclust rect.hclust complete.cases
#' @importFrom graphics plot
#' @export
plotGeneDendrogram <- function(se, assay_name = "norm_counts") {

  # 1. Check metadata
  meta <- S4Vectors::metadata(se)$clustering_info
  if (is.null(meta) || meta$method != "hierarchical") {
    stop("Dendrograms are only available if runClustering(..., method='hierarchical') was used.")
  }

  # 2. Extract and Scale
  if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", assay_name))
  }

  mat <- SummarizedExperiment::assay(se, assay_name)

  # 3. Exact replication of the runClustering logic
  message("Reconstructing dendrogram...")

  # Scale rows: subtract mean, divide by SD
  mat_scaled <- t(scale(t(mat)))

  # Remove zero-variance genes that cause Dist to fail
  keep_idx <- stats::complete.cases(mat_scaled)
  mat_scaled <- mat_scaled[keep_idx, , drop = FALSE]

  if (nrow(mat_scaled) < 2) {
    stop("Not enough genes with variance to build a dendrogram.")
  }

  # 4. Math
  d <- stats::dist(mat_scaled, method = "euclidean")
  hc <- stats::hclust(d, method = "ward.D2")

  # 5. Plotting
  # graphics::plot explicit
  graphics::plot(hc,
                 labels = FALSE,
                 hang = -1,
                 main = "Hierarchical Clustering Dendrogram",
                 xlab = paste("Genes (n =", nrow(mat_scaled), ")"),
                 ylab = "Distance (Ward.D2)",
                 sub = "")

  # Add red boxes if k was specified
  if (!is.null(meta$k) && !is.na(meta$k)) {
    stats::rect.hclust(hc, k = meta$k, border = "firebrick")
  }

  return(invisible(NULL))
}

#' Plot Volcano Plot with Labels
#'
#' Generates a Volcano Plot comparing two groups. Performs a row-wise t-test
#' and highlights significant genes based on p-value and fold change thresholds.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param group_col Character string. Column in \code{colData(se)} defining groups.
#' @param group1 Character string. The numerator group (e.g., "Treatment").
#' @param group2 Character string. The denominator group (e.g., "Control").
#' @param p_threshold Numeric. P-value cutoff for significance. Default 0.05.
#' @param fc_threshold Numeric. Log2 Fold Change cutoff (absolute value). Default 1.0.
#' @param n_label Integer. Number of top significant genes to label. Default 10.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#' library(ggplot2)
#'
#' # Generate random data (1000 genes x 10 samples)
#' # We simulate log-expression values (e.g., ~ N(10, 2))
#' mat <- matrix(rnorm(10000, mean = 10, sd = 2), nrow = 1000, ncol = 10)
#' rownames(mat) <- paste0("Gene", 1:1000)
#' colnames(mat) <- paste0("Sample", 1:10)
#'
#' # 2. Inject Signal (Simulate Differential Expression)
#' # "Upregulate" the first 10 genes in the first 5 samples (Treatment)
#' # "Downregulate" the next 10 genes
#' mat[1:10, 1:5]  <- mat[1:10, 1:5] + 3   # Up in Treatment
#' mat[11:20, 1:5] <- mat[11:20, 1:5] - 3  # Down in Treatment
#'
#' # Create Metadata
#' col_data <- data.frame(
#'   Condition = rep(c("Treatment", "Control"), each = 5),
#'   row.names = colnames(mat)
#' )
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat),
#'                            colData = col_data)
#'
#' # 3. Generate Volcano Plot
#' # Compares "Treatment" vs "Control" using the "Condition" column
#' p <- plotVolcano(se,
#'                  group_col = "Condition",
#'                  group1 = "Treatment",
#'                  group2 = "Control",
#'                  p_threshold = 0.01,
#'                  fc_threshold = 1.5)
#'
#' # 4. Render Plot
#' print(p)
#'
#' @import ggplot2
#' @importFrom ggrepel geom_text_repel
#' @importFrom SummarizedExperiment colData assay assays
#' @importFrom stats t.test complete.cases
#' @export
plotVolcano <- function(se, group_col, group1, group2,
                        p_threshold = 0.05, fc_threshold = 1.0, n_label = 10) {

  # 1. Check Metadata
  meta <- SummarizedExperiment::colData(se)
  if (!group_col %in% colnames(meta)) stop(paste("Column", group_col, "not found in colData."))

  # 2. Extract and subset data
  mat <- SummarizedExperiment::assay(se, "norm_counts")

  # Identify samples for each group
  s1 <- rownames(meta)[meta[[group_col]] == group1]
  s2 <- rownames(meta)[meta[[group_col]] == group2]

  # Validation
  if (length(s1) < 2 || length(s2) < 2) stop("Need at least 2 samples per group for statistics.")

  message(sprintf("Comparing %s (n=%d) vs %s (n=%d)...", group1, length(s1), group2, length(s2)))

  # 3. Calculate Stats (Row-wise T-test)
  res_list <- apply(mat, 1, function(x) {
    tryCatch({
      # Subset values for the two groups
      vals1 <- x[s1]
      vals2 <- x[s2]

      t_obj <- stats::t.test(vals1, vals2)

      # LogFC = Mean(Group1) - Mean(Group2) (log-data input)
      lfc <- mean(vals1, na.rm=TRUE) - mean(vals2, na.rm=TRUE)
      c(lfc, t_obj$p.value)
    }, error = function(e) c(NA, NA))
  })

  res <- as.data.frame(t(res_list))
  colnames(res) <- c("logFC", "pval")
  res$Gene <- rownames(res)
  res <- res[stats::complete.cases(res), ]

  # 4. Assign Significance Status

  res$Status <- "NS"
  res$Status[res$logFC > fc_threshold & res$pval < p_threshold] <- "Up"
  res$Status[res$logFC < -fc_threshold & res$pval < p_threshold] <- "Down"

  # 5. Select Labels (Top N by P-value)
  sig_genes <- res[res$Status != "NS", ]
  if (nrow(sig_genes) > 0) {
    top_genes <- sig_genes[order(sig_genes$pval), ][1:min(n_label, nrow(sig_genes)), ]
  } else {
    top_genes <- data.frame() # Empty frame if no sig genes
  }

  # 6. Plot
  cols <- c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey80") # Scientific Red/Blue

  p <- ggplot2::ggplot(res, ggplot2::aes(x = logFC, y = -log10(pval), color = Status)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.5) +
    ggplot2::scale_color_manual(values = cols) +
    ggplot2::theme_bw() +
    # Threshold lines
    ggplot2::geom_vline(xintercept = c(-fc_threshold, fc_threshold), linetype = "dashed", alpha = 0.5) +
    ggplot2::geom_hline(yintercept = -log10(p_threshold), linetype = "dashed", alpha = 0.5) +
    ggplot2::labs(
      title = paste("Volcano Plot:", group1, "vs", group2),
      subtitle = sprintf("Highlighting top %d significant genes", n_label),
      x = "Log2 Fold Change",
      y = "-Log10 P-value"
    )

  # Add labels only if genes exist
  if (nrow(top_genes) > 0) {
    p <- p + ggrepel::geom_text_repel(
      data = top_genes,
      ggplot2::aes(label = Gene),
      color = "black",
      box.padding = 0.5,
      max.overlaps = Inf
    )
  }

  return(p)
}
