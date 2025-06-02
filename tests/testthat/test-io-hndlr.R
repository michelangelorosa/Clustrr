test_that("Valid CSV loads correctly", {
  tmp <- tempfile(fileext = ".csv")
  write.csv(data.frame(gene=c("A","B"), s1=c(1,2), s2=c(3,4)), tmp, row.names=FALSE)
  se <- load_expression_data(tmp)
  expect_equal(dim(se), c(2,2))
  expect_identical(rownames(se), c("A","B"))
  expect_true(is.numeric(SummarizedExperiment::assay(se, "counts")))
})


test_that("Invalid CSV throws errors", {
  # No gene column
  tmp <- tempfile(fileext = ".csv")
  write.csv(data.frame(s1=c(1)), tmp, row.names=FALSE)
  expect_error(load_expression_data(tmp), "at least 2 columns")

  # Non-numeric values
  tmp <- tempfile(fileext = ".csv")
  write.csv(data.frame(gene=c("A"), s1=c("foo")), tmp, row.names=FALSE)
  expect_error(load_expression_data(tmp), "Non-numeric values")
})

test_that("ExpressionSet conversion works", {
  eset <- Biobase::ExpressionSet(
    matrix(rnorm(100), nrow=10, dimnames=list(1:10, letters[1:10]))
  )
  se <- load_expression_data(eset)
  expect_s4_class(se, "SummarizedExperiment")
  expect_identical(dim(se), c(10L, 10L))
})
