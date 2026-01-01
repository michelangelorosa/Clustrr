library(testthat)
library(Clustrr)
library(SummarizedExperiment)
library(ggplot2)

# Helper to create valid data
make_test_se <- function() {
  # Create 3 distinct groups of samples to ensure PCA works well
  # Genes 1-10 high in Group A, Genes 11-20 high in Group B, etc.
  m <- matrix(rnorm(1000), nrow = 100, ncol = 10)
  colnames(m) <- paste0("Sample", 1:10)
  rownames(m) <- paste0("Gene", 1:100)

  # Inject signal
  m[1:10, 1:3] <- m[1:10, 1:3] + 5 # Group A
  m[11:20, 4:6] <- m[11:20, 4:6] + 5 # Group B

  se <- SummarizedExperiment(
    assays = list(norm_counts = m),
    colData = data.frame(Group = c(rep("A",3), rep("B",3), rep("C",4)))
  )
  return(se)
}

test_that("runPCA calculates and stores results correctly", {
  se <- make_test_se()

  # Run PCA
  se <- runPCA(se, n_top = 50)

  # 1. Check Metadata storage
  expect_true("PCA" %in% names(S4Vectors::metadata(se)))
  pca_data <- S4Vectors::metadata(se)$PCA

  # 2. Check internal structure
  expect_true(all(c("coords", "sdev", "rotation") %in% names(pca_data)))

  # 3. Check Dimensions (10 samples = 10 rows in coords)
  expect_equal(nrow(pca_data$coords), 10)
})

test_that("plotPCA creates a ggplot object", {
  se <- make_test_se()

  # DEBUG: What functions are available?
  print(ls("package:S4Vectors")[1:10])
  print(exists("metadata"))
  print(find("metadata"))

  p <- plotClustrrPCA(se, color_by = "Group")
  expect_s3_class(p, "ggplot")
})

test_that("detectOutlierSamples identifies clear outliers", {
  # 1. Setup: 20 samples, 100 genes
  counts <- matrix(rnorm(2000), nrow = 100, ncol = 20)
  colnames(counts) <- paste0("S", 1:20)

  # Make Sample 10 a MASSIVE outlier
  counts[, 10] <- counts[, 10] + 100

  se <- SummarizedExperiment::SummarizedExperiment(assays = list(norm_counts = counts))

  # 2. Run detection (Decoupled)
  # First, check that the warning occurs
  testthat::expect_warning(
    detectOutlierSamples(se, sd_threshold = 2),
    regexp = "Potential outliers detected"
  )

  # Second, capture the actual object (suppress the warning so it doesn't clutter the console)
  se <- suppressWarnings(detectOutlierSamples(se, sd_threshold = 2))

  # 3. Check results in colData
  # se is now guaranteed to be the SE object, so colData() will work
  expect_true("IsOutlier" %in% names(SummarizedExperiment::colData(se)))

  # Sample 10 should be TRUE
  expect_true(SummarizedExperiment::colData(se)$IsOutlier[10])

  # Sample 1 (normal) should be FALSE
  expect_false(SummarizedExperiment::colData(se)$IsOutlier[1])
})

test_that("plotDataDistribution handles boxplots and density", {
  se <- make_test_se()

  p1 <- plotDataDistribution(se, type = "density")
  expect_s3_class(p1, "ggplot")

  p2 <- plotDataDistribution(se, type = "boxplot")
  expect_s3_class(p2, "ggplot")
})

test_that("plotExploratoryHeatmap runs without error", {
  se <- make_test_se()

  # pheatmap returns a list, not a ggplot, and draws to the device.
  # We just check that it doesn't crash.
  expect_error(plotExploratoryHeatmap(se, n_genes = 10), NA)
})
