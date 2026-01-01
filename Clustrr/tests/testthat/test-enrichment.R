library(testthat)
library(Clustrr)
library(SummarizedExperiment)

# --- Setup: Create a "Perfect" Enrichment Scenario ---
make_enrichment_se <- function() {
  # 100 Genes total
  genes <- paste0("Gene", 1:100)

  # Create SE
  se <- SummarizedExperiment(assays = list(counts = matrix(0, 100, 5)))
  rownames(se) <- genes

  # Assign Clusters in rowData
  # Cluster 1: Gene1 to Gene10 (Perfect overlap with Pathway A)
  # Cluster 2: Gene11 to Gene20
  clusters <- rep(NA_character_, 100)
  clusters[1:10] <- "C1"
  clusters[11:20] <- "C2"
  rowData(se)$Cluster <- clusters

  return(se)
}

# Helper specifically for GSEA ranking
make_gsea_se <- function() {
  se <- make_enrichment_se()
  # Create a LogFC column in rowData
  # Genes 1-10 (Pathway A) will have very high LogFC
  logfcs <- rnorm(100, mean = 0, sd = 1)
  logfcs[1:10] <- runif(10, 5, 10)
  rowData(se)$logFC <- logfcs
  return(se)
}

test_that("runClusterEnrichment detects perfect overlap", {
  se <- make_enrichment_se()

  # Mock Gene Sets
  # Pathway A contains exactly the genes in Cluster 1
  gene_sets <- list(
    PathwayA = paste0("Gene", 1:10),       # 100% overlap with C1
    PathwayB = paste0("Gene", 80:90)       # No overlap
  )

  # Run Enrichment
  se <- runClusterEnrichment(se, gene_sets, p_adj_cutoff = 1.0)

  # 1. Check Results Storage
  res <- metadata(se)$enrichment_results
  expect_true(is.data.frame(res))
  expect_gt(nrow(res), 0)

  # 2. Check Logic
  # Cluster 1 should be significantly enriched for Pathway A
  # We expect 10 hits and a tiny p-value
  c1_res <- res[res$Cluster == "C1" & res$Pathway == "PathwayA", ]
  expect_equal(c1_res$Hits, 10)
  expect_lt(c1_res$P_Value, 0.001)

  # 3. Check non-overlap
  # Cluster 1 vs Pathway B has 0 hits.
  # Our function removes 0-hit pathways from the results table entirely.
  c1_bad <- res[res$Cluster == "C1" & res$Pathway == "PathwayB", ]
  expect_equal(nrow(c1_bad), 0)
})

test_that("runClusterEnrichment handles empty intersections gracefully", {
  # Use the local helper defined above to ensure test is self-contained
  se <- make_enrichment_se()

  # Create a gene set that is completely disjoint (e.g., "X1", "X2")
  # This simulates a user providing Mouse pathways for Human data
  gene_sets <- list(
    Pathway_Z = c("X1", "X2", "X3")
  )

  # Expect an ERROR because 0 genes match the background.
  expect_error(
    runClusterEnrichment(se, gene_sets),
    regexp = "No genes from 'gene_sets' found in the background universe"
  )
})

test_that("readGMT parses files correctly", {
  # Create a temp .gmt file
  tmp_file <- tempfile(fileext = ".gmt")
  # Format: NAME <tab> DESC <tab> GENE1 <tab> GENE2...
  writeLines(c("Path1\tDesc\tG1\tG2\tG3", "Path2\tna\tG4\tG5"), tmp_file)

  gs <- readGMT(tmp_file)

  expect_type(gs, "list")
  expect_equal(names(gs), c("Path1", "Path2"))
  expect_equal(gs$Path1, c("G1", "G2", "G3"))

  unlink(tmp_file)
})

test_that("plotEnrichment creates a plot", {
  se <- make_enrichment_se()
  gene_sets <- list(PathwayA = paste0("Gene", 1:10))

  # Ensure we get a result
  se <- runClusterEnrichment(se, gene_sets, p_adj_cutoff = 1.0)

  p <- plotEnrichment(se)
  expect_s3_class(p, "ggplot")
})

test_that("Input validation works", {
  se <- make_enrichment_se()
  # Remove clusters to trigger error
  rowData(se)$Cluster <- NULL

  expect_error(runClusterEnrichment(se, list(A="G1")), "No clusters found")
})

test_that("runGSEA identifies highly ranked pathways", {
  skip_if_not_installed("fgsea")
  set.seed(42) # Ensure reproducibility for permutations

  se <- make_gsea_se()
  gene_sets <- list(
    PathwayA = paste0("Gene", 1:10), # These have high LogFC in our helper
    PathwayB = paste0("Gene", 50:60)
  )

  # 1. Run the function (returns SE)
  se <- runGSEA(se, gene_sets, rank_by = "logFC")

  # 2. Extract the actual dataframe from metadata
  res <- S4Vectors::metadata(se)$gsea_results

  # 3. Now run the expectations
  expect_true(is.data.frame(res))
  expect_gt(nrow(res), 0)

  # PathwayA should have a positive Enrichment Score (ES)
  pathA <- res[res$pathway == "PathwayA", ]
  expect_gt(pathA$ES, 0)
  expect_lt(pathA$pval, 0.05)
})
test_that("runGSEA fails gracefully with missing rank column", {
  se <- make_enrichment_se() # No logFC column here
  expect_error(runGSEA(se, list(A="G1"), rank_by = "logFC"),
               "Ranking column 'logFC' not found")
})
