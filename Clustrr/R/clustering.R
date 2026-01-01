# ==============================================================================
# MODULE: Gene Clustering
# Purpose: Group genes with similar expression patterns.
# ==============================================================================

#' Run Gene Clustering
#'
#' Clusters genes (rows) based on their expression patterns across samples.
#' Results are stored in the \code{rowData} of the object. Genes with zero
#' variance across samples are automatically filtered out and assigned \code{NA}.
#' Supported methods: K-Means, Hierarchical Clustering, DBSCAN.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param method Character string. One of \code{"kmeans"}, \code{"hierarchical"},
#'   or \code{"dbscan"}.
#' @param n_clusters Integer. Target number of clusters (k). Used for
#'   \code{"kmeans"} and \code{"hierarchical"}.
#' @param assay_name Character string. The assay to use for clustering.
#'   Defaults to \code{"norm_counts"}.
#' @param scale Logical. Whether to Z-score normalise rows (genes) before
#'   clustering. Default is \code{TRUE}.
#' @param eps Numeric. The epsilon parameter for DBSCAN (distance threshold).
#' @param minPts Integer. The minimum number of points required to form a
#'   dense region in DBSCAN.
#'
#' @return The \code{se} object with a new \code{Cluster} column added to
#'   \code{\link[SummarizedExperiment]{rowData}(se)}.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Generate synthetic data (100 genes x 10 samples)
#' mat <- matrix(rnorm(1000), nrow = 100, ncol = 10)
#' rownames(mat) <- paste0("Gene", 1:100)
#' colnames(mat) <- paste0("Sample", 1:10)
#'
#' # Create Structure so clustering has something to find:
#' # Group A (Genes 1-30): High in first 5 samples
#' mat[1:30, 1:5] <- mat[1:30, 1:5] + 3
#'
#' # Group B (Genes 31-60): High in last 5 samples
#' mat[31:60, 6:10] <- mat[31:60, 6:10] + 3
#'
#' # Group C (Genes 61-100): Random noise (no added signal)
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat))
#'
#' # 2. Run K-Means Clustering (Targeting 3 clusters)
#' se_km <- runClustering(se, method = "kmeans", n_clusters = 3)
#'
#' # Inspect results: Check distribution of genes per cluster
#' table(rowData(se_km)$Cluster)
#'
#' # 3. Run Hierarchical Clustering
#' se_hc <- runClustering(se, method = "hierarchical", n_clusters = 3)
#'
#' # 4. Check Metadata to see what parameters were used
#' print(metadata(se_km)$clustering_info)
#'
#' @importFrom SummarizedExperiment assay assays rowData rowData<-
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom stats kmeans hclust dist cutree na.omit
#' @importFrom dbscan dbscan
#' @export
runClustering <- function(se,
                          method = c("kmeans", "hierarchical", "dbscan"),
                          n_clusters = 5,
                          assay_name = "norm_counts",
                          scale = TRUE,
                          eps = 0.5,
                          minPts = 5) {

  method <- match.arg(method)
  if (!assay_name %in% names(SummarizedExperiment::assays(se))) {
    stop(sprintf("Assay '%s' not found.", assay_name))
  }

  mat <- SummarizedExperiment::assay(se, assay_name)

  # 1. Pre-processing: Scaling (Z-score Rows)
  if (scale) {
    message("Scaling expression matrix (Z-scoring rows)...")

    # Preserve row names BEFORE scaling
    gene_names <- rownames(mat)

    # Scale operates on columns, so we transpose twice
    mat_scaled <- t(scale(t(mat)))
    rownames(mat_scaled) <- gene_names  # Reassign row names

    # Filter out genes that became NaN (Zero Variance)
    keep_idx <- complete.cases(mat_scaled)
    if (sum(!keep_idx) > 0) {
      warning(sprintf("Removed %d genes with zero variance.", sum(!keep_idx)))
      mat_scaled <- mat_scaled[keep_idx, , drop = FALSE]
      # Row names are preserved through subsetting
    }
  } else {
    mat_scaled <- mat
  }

  # 2. Run Algorithm
  message(sprintf("Running %s on %d genes...", method, nrow(mat_scaled)))

  cluster_ids <- switch(method,
                        "kmeans"       = .clusterKMeans(mat_scaled, k = n_clusters),
                        "hierarchical" = .clusterHierarchical(mat_scaled, k = n_clusters),
                        "dbscan"       = .clusterDBSCAN(mat_scaled, eps = eps, minPts = minPts)
  )

  # 3. Store Results
  # Create empty vector for all genes
  all_clusters <- rep(NA_character_, nrow(se))
  names(all_clusters) <- rownames(se)

  # Fill in the clustered genes
  if (length(cluster_ids) > 0) {
    # Match by gene names to ensure alignment
    matching_genes <- intersect(names(cluster_ids), rownames(se))
    all_clusters[matching_genes] <- as.character(cluster_ids[matching_genes])
  }

  SummarizedExperiment::rowData(se)$Cluster <- all_clusters

  # 4. Update Metadata
  meta <- S4Vectors::metadata(se)
  meta$clustering_info <- list(
    method = method,
    k = if(method != "dbscan") n_clusters else length(unique(stats::na.omit(cluster_ids))),
    date = Sys.time()
  )
  S4Vectors::metadata(se) <- meta

  message("Clustering complete.")
  return(se)
}

# --- Internal Helpers ---

#' @noRd
.clusterKMeans <- function(mat, k) {
  # nstart=25 ensures robust initialization
  km <- stats::kmeans(mat, centers = k, nstart = 25)
  res <- km$cluster

  # Re-attach names so rowData mapping knows which gene is which
  names(res) <- rownames(mat)
  return(res)
}

#' Internal hierarchical clustering using Ward.D2
#' @noRd
.clusterHierarchical <- function(mat, k) {
  # Euclidean distance + Ward's method
  d <- stats::dist(mat, method = "euclidean")
  hc <- stats::hclust(d, method = "ward.D2")
  res <- stats::cutree(hc, k = k)

  # Re-attach names
  names(res) <- rownames(mat)
  return(res)
}

#' @noRd
.clusterDBSCAN <- function(mat, eps, minPts) {
  if (!requireNamespace("dbscan", quietly = TRUE)) {
    stop("Package 'dbscan' needed for this function to work. Please install it.")
  }
  res <- dbscan::dbscan(mat, eps = eps, minPts = minPts)
  ids <- res$cluster

  # Ensure names are present
  names(ids) <- rownames(mat)
  return(ids)
}
