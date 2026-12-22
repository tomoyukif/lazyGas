test_that("buildLazyGas documents lazygas_store parameter", {
  expect_true("lazygas_store" %in% names(formals(lazyGas::buildLazyGas)))
})

test_that("LazyGas has store slot", {
  expect_true("store" %in% methods::slotNames("LazyGas"))
})

test_that(".store_apply_meta_colnames tolerates length mismatch", {
  df5 <- data.frame(
    peak_ID = 1L,
    variant_ID = "m1",
    FDR = 0.1,
    negLog10P = 2,
    grouped_with = 1L,
    stringsAsFactors = FALSE
  )
  meta6 <- c(
    "peak_ID", "variant_ID", "FDR", "negLog10P",
    "grouped_with", "full_vs_reduce_pvalue"
  )
  ## Must not error; keep parquet colnames when meta width differs
  out <- lazyGas:::.store_apply_meta_colnames(df5, meta6)
  expect_identical(ncol(out), 5L)
  expect_identical(names(out), names(df5))

  df6 <- cbind(df5, full_vs_reduce_pvalue = 0.5)
  out6 <- lazyGas:::.store_apply_meta_colnames(df6, meta6)
  expect_identical(names(out6), meta6)
})

test_that("empty recalc groups use full canonical schema", {
  empty <- lazyGas:::.store_recalc_groups_empty_df(NULL)
  expect_identical(
    names(empty),
    lazyGas:::.store_recalc_groups_col_names_default()
  )
  expect_equal(nrow(empty), 0L)
})
