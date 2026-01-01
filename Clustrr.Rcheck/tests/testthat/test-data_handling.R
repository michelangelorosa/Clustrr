library(testthat)
library(Clustrr) # Loads your package functions

test_that("loadExpressionData handles Flat Files (CSV/XLSX) correctly", {
  # --- SETUP: Generate temporary fake data on the fly ---
  # We use tempfile() so we don't pollute your hard drive
  tmp_expr <- tempfile(fileext = ".csv")
  tmp_meta <- tempfile(fileext = ".csv")

  # Create a matrix: 3 Genes x 2 Samples
  expr_data <- data.frame(
    GeneID = c("G1", "G2", "G3"),
    Sample1 = c(10, 20, 30),
    Sample2 = c(5, 15, 25)
  )

  # Create metadata: 2 Samples
  meta_data <- data.frame(
    SampleID = c("Sample1", "Sample2"),
    Group = c("Control", "Treatment")
  )

  # Write these to the temporary location
  readr::write_csv(expr_data, tmp_expr)
  readr::write_csv(meta_data, tmp_meta)

  # --- EXECUTE: Run your function ---
  se <- loadExpressionData(expression_file = tmp_expr, annotation_file = tmp_meta)

  # --- VERIFY: Did it work? ---
  expect_s4_class(se, "SummarizedExperiment")
  expect_equal(dim(se), c(3, 2)) # Should be 3 rows, 2 columns
  expect_equal(colnames(se), c("Sample1", "Sample2"))

  # Cleanup (good practice)
  unlink(c(tmp_expr, tmp_meta))
})

test_that("loadExpressionData rejects single-sample files", {
  # --- SETUP: Invalid 1-sample data ---
  tmp_expr <- tempfile(fileext = ".csv")
  tmp_meta <- tempfile(fileext = ".csv")

  # Only 1 sample column (S1) + GeneID = 2 columns total
  write.csv(data.frame(g="G1", S1=1), tmp_expr, row.names=FALSE)
  write.csv(data.frame(s="S1", m="A"), tmp_meta, row.names=FALSE)

  # --- VERIFY: Expect the specific "at least 2 samples" error ---
  expect_error(
    loadExpressionData(tmp_expr, tmp_meta),
    fixed=TRUE,
    "Expression file must have at least two columns (GeneID and one sample)."
  )

  unlink(c(tmp_expr, tmp_meta))
})

test_that("loadExpressionData detects sample mismatches (on valid multi-sample data)", {
  # --- SETUP: Valid 2-sample data, but mismatched IDs ---
  tmp_expr <- tempfile(fileext = ".csv")
  tmp_meta <- tempfile(fileext = ".csv")

  # Expression has S1, S2
  expr <- data.frame(G="G1", S1=1, S2=2)
  # Annotation has S3, S4 -> Mismatch!
  meta <- data.frame(ID=c("S3", "S4"), Group=c("A", "B"))

  write.csv(expr, tmp_expr, row.names=FALSE)
  write.csv(meta, tmp_meta, row.names=FALSE)

  # --- VERIFY: Expect the "IDs do not match" error ---
  expect_error(
    loadExpressionData(tmp_expr, tmp_meta),
    "Sample IDs do not match"
  )

  unlink(c(tmp_expr, tmp_meta))
})

test_that("loadExpressionData handles Gemma IDs (Network required)", {
  # Skip this test if we have no internet or if gemma.R isn't installed
  skip_if_offline()
  skip_if_not_installed("gemma.R")

  # Use a small, known dataset (GSE34404 is a good one)
  # We wrap it in try() just in case the Gemma server is down
  se_geo <- try(loadExpressionData(geo_accession = "GSE34404"), silent = TRUE)

  if (!inherits(se_geo, "try-error")) {
    expect_s4_class(se_geo, "SummarizedExperiment")
    # Check if your custom Condition logic worked
    expect_true("Condition" %in% names(SummarizedExperiment::colData(se_geo)))
  }
})
test_that("loadExpressionData automatically aligns mixed-up sample orders", {
  # --- SETUP: Mismatched Order ---
  tmp_expr <- tempfile(fileext = ".csv")
  tmp_meta <- tempfile(fileext = ".csv")

  # Expression: Sample2 (10), Sample1 (20)
  expr <- data.frame(Gene="G1", Sample2=10, Sample1=20)

  # Annotation: Sample1, Sample2 (Standard order)
  meta <- data.frame(ID=c("Sample1", "Sample2"), Group=c("A", "B"))

  write.csv(expr, tmp_expr, row.names=FALSE)
  write.csv(meta, tmp_meta, row.names=FALSE)

  # --- EXECUTE ---
  # This should trigger the message: "Reordering expression matrix..."
  se <- loadExpressionData(tmp_expr, tmp_meta)

  # --- VERIFY ---
  # 1. Check order matches Annotation (Sample1, then Sample2)
  expect_equal(colnames(se), c("Sample1", "Sample2"))

  # 2. CRITICAL: Check data integrity.
  # Sample1 was 20 in the CSV. It must still be 20 in the object.
  # If the code just renamed columns without swapping data, this would be 10 (ERROR).
  matrix_data <- SummarizedExperiment::assay(se, "raw_counts")
  expect_equal(matrix_data["G1", "Sample1"], 20)

  unlink(c(tmp_expr, tmp_meta))
})

test_that("loadExpressionData catches argument errors", {
  # 1. No input provided
  expect_error(loadExpressionData(), "Please specify exactly one method")

  # 2. Too many inputs provided (File + Gemma)
  # We pass a dummy file path; it doesn't need to exist for this check to trigger first
  expect_error(
    loadExpressionData(expression_file="x.csv", annotation_file="y.csv", geo_accession="GSE1"),
    "Please specify exactly one method"
  )
})
