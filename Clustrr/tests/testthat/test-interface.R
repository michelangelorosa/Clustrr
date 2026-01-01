# tests/testthat/test-interface.R

library(testthat)
library(Clustrr)

# Define mock values needed to satisfy the function calls (don't need to be real files)
mock_file_path <- "data/dummy.csv"
mock_geo_accession <- "GSE00000"
mock_eset <- Biobase::ExpressionSet()

test_that("loadExpressionData requires exactly one valid input method", {

  # 1. Zero inputs provided (should error)
  expect_error(
    loadExpressionData(),
    "Please specify exactly one method of input:",
    fixed = TRUE
  )

  # 2. Too many inputs provided (GEO + Files) (should error)
  expect_error(
    loadExpressionData(
      geo_accession = mock_geo_accession,
      expression_file = mock_file_path,
      annotation_file = mock_file_path
    ),
    "Please specify exactly one method of input:",
    fixed = TRUE
  )

  # 3. Incomplete file input (missing annotation_file) (should error)
  expect_error(
    loadExpressionData(expression_file = mock_file_path),
    "Please specify exactly one method of input:",
    fixed = TRUE,
    info = "Should error because file input requires both expression_file AND annotation_file."
  )

  # 4. Incomplete file input (missing expression_file) (should error)
  expect_error(
    loadExpressionData(annotation_file = mock_file_path),
    "Please specify exactly one method of input:",
    fixed = TRUE
  )
})
