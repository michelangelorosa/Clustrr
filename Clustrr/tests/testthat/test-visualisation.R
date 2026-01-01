library(testthat)
library(Clustrr)
library(SummarizedExperiment)

# Setup
make_viz_se <- function() {
  m <- matrix(rnorm(200), nrow = 20, ncol = 10)
  rownames(m) <- paste0("G", 1:20)
  colnames(m) <- paste0("S", 1:10)
  se <- SummarizedExperiment(
    assays = list(norm_counts = m),
    colData = data.frame(Condition = c(rep("A", 5), rep("B", 5)))
  )
  return(se)
}

test_that("plotClustrrPCA returns ggplot", {
  se <- make_viz_se()
  p <- plotClustrrPCA(se, color_by = "Condition")
  expect_s3_class(p, "ggplot")
})

test_that("plotClusterHeatmap runs without error", {
  se <- make_viz_se()
  # Mock clustering
  rowData(se)$Cluster <- rep(c("1", "2"), each = 10)
  expect_error(plotClusterHeatmap(se), NA)
})

test_that("plotVolcano calculates stats and returns ggplot", {
  se <- make_viz_se()
  p <- plotVolcano(se, group_col = "Condition", group1 = "A", group2 = "B")
  expect_s3_class(p, "ggplot")
  expect_true("logFC" %in% colnames(p$data))
})

test_that("plotGeneDendrogram handles missing data", {
  se <- make_viz_se()
  # Should fail because no hierarchical clustering was run
  expect_error(plotGeneDendrogram(se))
})
