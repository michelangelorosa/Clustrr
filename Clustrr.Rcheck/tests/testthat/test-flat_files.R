# tests/testthat/test-flat_files.R

library(testthat)
library(SummarizedExperiment)
library(readr)

# --- Setup: Create Temporary Files for Testing ---

# Data: 3 Genes, 3 Samples (S1, S2, S3)
expr_data <- data.frame(
  GeneID = c("G1", "G2", "G3"),
  S2 = c(10, 20, 30),
  S3 = c(100, 200, 300),
  S1 = c(1, 2, 3)
)

# Metadata: Samples S1, S2, S3 (Sorted order)
meta_data <- data.frame(
  SampleID = c("S1", "S2", "S3"),
  Condition = c("Ctrl", "Treat", "Treat")
)

tmp_expr <- tempfile(fileext = ".csv")
tmp_meta <- tempfile(fileext = ".csv")
readr::write_csv(expr_data, tmp_expr)
readr::write_csv(meta_data, tmp_meta)

test_that(".readFlatFilesToSE successfully loads, converts, and aligns data", {

  # 1. Successful Load (and message about reordering)
  expect_message(
    se <- .readFlatFilesToSE(tmp_expr, tmp_meta),
    "Sample order mismatch detected"
  )

  # 2. Check structure
  expect_s4_class(se, "SummarizedExperiment")
  expect_equal(dim(se), c(3, 3))
  expect_equal(assayNames(se), "raw_counts")

  # 3. Check Alignment (Should be S1, S2, S3 to match meta_data order)
  expect_equal(colnames(se), meta_data$SampleID)

  # 4. Check specific value to ensure correct reordering (G1:S1 should be 1)
  expect_equal(assay(se, "raw_counts")["G1", "S1"], 1)
})

test_that(".readFlatFilesToSE validation checks fire correctly", {

  # 1. Test Mismatched Sample IDs (different set of IDs)
  tmp_bad_meta <- tempfile(fileext = ".csv")
  readr::write_csv(data.frame(SampleID = c("S1", "S5", "S6"), Grp = "A"), tmp_bad_meta)
  expect_error(
    .readFlatFilesToSE(tmp_expr, tmp_bad_meta),
    "Sample IDs do not match."
  )

  # 2. Test Non-numeric data in expression matrix
  tmp_non_numeric_expr <- tempfile(fileext = ".csv")
  tmp_meta <- tempfile(fileext = ".csv")

  # Create data where samples match, but one data point is a character string
  readr::write_csv(
    data.frame(
      GeneID = c("G1", "G2"),
      S1 = c(10, 20),           # Numeric
      S2 = c(30, "ROGUE_TEXT") # **ROGUE TEXT HERE**
    ),
    tmp_non_numeric_expr
  )
  readr::write_csv(data.frame(SampleID = c("S1", "S2"), Grp = "A"), tmp_meta)

  # The test should now proceed past the sample count check (S1, S2 match)
  # and fail on the final 'if (!is.numeric(expr_matrix))' check.
  expect_error(
    Clustrr:::.readFlatFilesToSE(tmp_non_numeric_expr, tmp_meta),
    "Expression data matrix contains non-numeric values.",
    info = "Check that the final conversion to matrix catches the non-numeric string."
  )
})
