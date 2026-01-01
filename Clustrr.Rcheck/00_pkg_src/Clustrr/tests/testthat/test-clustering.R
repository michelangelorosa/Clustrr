library(testthat)
library(Clustrr)
library(SummarizedExperiment)

# Helper to create data
make_cluster_se <- function() {
  m <- matrix(rnorm(500), nrow = 50, ncol = 10)
  rownames(m) <- paste0("Gene", 1:50)
  colnames(m) <- paste0("Sample", 1:10)
  # Inject signal
  m[1:25, 1:5] <- m[1:25, 1:5] + 3
  SummarizedExperiment(assays = list(norm_counts = m))
}

test_that("Zero-variance genes are filtered and labeled NA", {
  # 1. Create matrix
  m <- matrix(rnorm(50), nrow = 5, ncol = 10)
  rownames(m) <- paste0("Gene", 1:5)
  # Row 6 is flat (variance = 0)
  m <- rbind(m, "Gene_Flat" = rep(10, 10))

  se <- SummarizedExperiment(assays = list(norm_counts = m))

  # 2. FOOLPROOF FIX: Check warning and get object separately
  # Check that the warning fires
  expect_warning(runClustering(se, method = "kmeans", n_clusters = 2), regexp = "Removed 1 genes")

  # Get the object silently to ensure 'se' is a SummarizedExperiment, not a warning
  se <- suppressWarnings(runClustering(se, method = "kmeans", n_clusters = 2))

  # 3. Check results
  clusters <- rowData(se)$Cluster
  names(clusters) <- rownames(se)

  expect_false(is.na(clusters["Gene1"]))
  expect_true(is.na(clusters["Gene_Flat"]))
})

test_that("DBSCAN runs correctly", {
  skip_if_not_installed("dbscan")

  # 1. Create a matrix where 10 genes are EXACTLY the same
  # and the other 40 are completely different random noise.
  set.seed(42)
  m <- matrix(runif(500, min = -1, max = 1), nrow = 50, ncol = 10)

  # Force first 10 genes to be identical "Cluster A"
  cluster_a_pattern <- c(10, -10, 10, -10, 10, -10, 10, -10, 10, -10)
  for(i in 1:10) {
    m[i, ] <- cluster_a_pattern
  }

  # Force next 10 genes to be identical "Cluster B"
  # (This gives DBSCAN more than one dense region to find)
  cluster_b_pattern <- c(-10, 10, -10, 10, -10, 10, -10, 10, -10, 10)
  for(i in 11:20) {
    m[i, ] <- cluster_b_pattern
  }

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(norm_counts = m),
    rowData = S4Vectors::DataFrame(gene_id = paste0("Gene", 1:50))
  )
  rownames(se) <- paste0("Gene", 1:50)

  # 2. Run DBSCAN with a very large EPS
  # Since our clusters are perfectly identical, their distance is 0.
  # Any EPS > 0 will catch them. Let's use 1 to be safe after Z-scoring.
  se <- expect_error(runClustering(se, method = "dbscan", eps = 1, minPts = 3), NA)

  # 3. Validation
  clusters <- SummarizedExperiment::rowData(se)$Cluster

  # actual is TRUE (all NA) means it found nothing.
  # With identical rows, it HAS to find them now.
  expect_false(all(is.na(clusters[1:10])),
               info = "DBSCAN failed to find the first identical gene cluster")
  expect_true("Cluster" %in% names(SummarizedExperiment::rowData(se)))
})
