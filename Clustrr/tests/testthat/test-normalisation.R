library(testthat)
library(Clustrr)
library(SummarizedExperiment)

test_that("normaliseData performs simple CPM correctly", {
  # --- SETUP: Manual Calculation Check ---
  # Create a simple 2x2 matrix
  # Gene 1: 10 counts in LibSize 100 -> 100,000 CPM
  # Gene 2: 20 counts in LibSize 100 -> 200,000 CPM
  counts <- matrix(c(10, 20, 40, 80), nrow=2)
  # ColSums: Sample1=30, Sample2=120

  se <- SummarizedExperiment(assays = list(raw_counts = counts))

  # --- EXECUTE ---
  # Log=FALSE so we can check raw CPM math
  se_cpm <- normaliseData(se, method = "CPM", log = FALSE)
  norm_mat <- assay(se_cpm, "norm_counts")

  # --- VERIFY ---
  # Sample 1: 10 / 30 * 1M = 333,333.33
  expect_equal(norm_mat[1,1], (10/30)*1e6)

  # Sample 2: 40 / 120 * 1M = 333,333.33 (Should be equal normalization!)
  expect_equal(norm_mat[1,2], (40/120)*1e6)
})

test_that("Quantile normalisation forces identical distributions", {
  # --- SETUP ---
  # Create two samples with very different ranges
  # S1: 1, 2, 3
  # S2: 10, 20, 30
  counts <- matrix(c(1, 2, 3, 10, 20, 30), nrow=3)
  se <- SummarizedExperiment(assays = list(raw_counts = counts))

  # --- EXECUTE ---
  # Quantile norm ensures sorted columns are identical
  se_q <- normaliseData(se, method = "Quantile", log = FALSE, pseudocount = 0)
  mat_q <- assay(se_q, "norm_counts")

  # --- VERIFY ---
  # The sorted values of Column 1 must equal sorted values of Column 2
  expect_equal(sort(mat_q[,1]), sort(mat_q[,2]))

  # Metadata update check
  expect_equal(metadata(se_q)$normalisation_info$method, "Quantile")
})

test_that("Log transformation logic works", {
  counts <- matrix(c(0, 100), nrow=2)
  se <- SummarizedExperiment(assays = list(raw_counts = counts))

  # --- EXECUTE ---
  # Method "None" just passes data through to the Log step
  se_log <- normaliseData(se, method = "None", log = TRUE, pseudocount = 1)
  mat_log <- assay(se_log, "norm_counts")

  # --- VERIFY ---
  # log2(0 + 1) should be 0
  expect_equal(mat_log[1,1], 0)
  # log2(100 + 1) should be approx 6.658
  expect_equal(mat_log[2,1], log2(101))
})

test_that("Input validation catches errors", {
  # 1. Wrong Assay Name
  se <- SummarizedExperiment(assays = list(wrong_name = matrix(1:4, 2)))
  expect_error(normaliseData(se), "Assay 'raw_counts' not found")

  # 2. Negative Values (Impossible for RNA-seq)
  se_neg <- SummarizedExperiment(assays = list(raw_counts = matrix(c(-1, 10), 2)))
  expect_error(normaliseData(se_neg), "contains negative values")
})

test_that("normaliseData preserves raw data and adds a new assay", {
  counts <- matrix(rnorm(100, 100, 10), 10, 10)
  se <- SummarizedExperiment(assays = list(raw_counts = counts))

  se_norm <- normaliseData(se, method = "CPM")

  # VERIFY: We should now have TWO assays
  expect_equal(length(assays(se_norm)), 2)
  expect_named(assays(se_norm), c("raw_counts", "norm_counts"))

  # VERIFY: The raw data is untouched
  expect_equal(assay(se_norm, "raw_counts"), counts)
})

test_that("normalisation handles matrices with many zeros", {
  # Explicitly ensure every column (Sample) has a sum > 0
  # We'll make a 3-gene, 2-sample matrix
  sparse_counts <- matrix(c(
    1,  10,  # Gene 1
    0,  0,   # Gene 2 (All zero gene - fine)
    0,  50   # Gene 3
  ), nrow = 3, byrow = TRUE)

  colnames(sparse_counts) <- c("S1", "S2")
  rownames(sparse_counts) <- c("G1", "G2", "G3")

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(raw_counts = sparse_counts)
  )

  # This should now pass because:
  # S1 sum = 1
  # S2 sum = 60
  expect_error(normaliseData(se, method = "CPM", log = TRUE, pseudocount = 1), NA)

  se_norm <- normaliseData(se, method = "CPM", log = TRUE, pseudocount = 1)
  expect_false(any(is.infinite(SummarizedExperiment::assay(se_norm, "norm_counts"))))
})

test_that("normaliseData respects the target_assay parameter", {
  counts <- matrix(1:4, 2)
  # Name the assay something non-standard
  se <- SummarizedExperiment(assays = list(my_custom_assay = counts))

  # This should fail if we don't specify the name
  expect_error(normaliseData(se, target_assay = "raw_counts"))

  # This should succeed
  se_norm <- normaliseData(se, target_assay = "my_custom_assay")
  expect_true("norm_counts" %in% names(assays(se_norm)))
})
