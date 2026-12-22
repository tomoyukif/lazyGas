test_that("compareAssoc returns lead comparison with primary and mlm columns", {
  skip_if_not_installed("GBScleanR")
  skip_if_not_installed("arrow")
  skip_if_not_installed("gaston")
  skip_if_not_installed("rtracklayer")

  ctx <- .run_sample_pipeline(pheno_name = "compare_trait", limit_peakcall = 3L)
  lg <- ctx$lg
  on.exit(.close_lg(lg), add = TRUE)

  cmp <- lazyGas::compareAssoc(
    object = lg,
    methods = c("glm", "mlm"),
    source = "recalc",
    phenotypes = ctx$pheno_name,
    store = TRUE
  )

  expect_true(is.data.frame(cmp))
  expect_gt(nrow(cmp), 0L)
  expect_true(all(c(
    "pheno", "peak_ID", "variant_ID",
    "P_primary", "negLog10P_primary",
    "P_glm", "P_mlm", "Coef_glm", "Coef_mlm"
  ) %in% names(cmp)))
  expect_true(any(is.finite(cmp$P_primary), na.rm = TRUE))
  expect_true(any(is.finite(cmp$P_mlm), na.rm = TRUE))
  expect_equal(attr(cmp, "methods_run"), c("glm", "mlm"))
  expect_equal(attr(cmp, "source"), "recalc")

  stored <- lazyGas::lazyData(
    object = lg,
    dataset = "compare",
    pheno = ctx$pheno_name
  )
  expect_equal(nrow(stored), nrow(cmp))
  expect_equal(stored$variant_ID, cmp$variant_ID)
})

test_that("compareAssoc records skipped rrBLUP without failing", {
  skip_if_not_installed("GBScleanR")
  skip_if_not_installed("arrow")
  skip_if_not_installed("gaston")
  skip_if_not_installed("rtracklayer")

  ctx <- .run_sample_pipeline(pheno_name = "compare_skip", limit_peakcall = 2L)
  lg <- ctx$lg
  on.exit(.close_lg(lg), add = TRUE)

  # Simulate Suggests package missing without uninstalling.
  cmp <- with_mocked_bindings(
    .compare_resolve_methods = function(methods) {
      list(
        run = setdiff(methods, "rrBLUP"),
        skipped = intersect(methods, "rrBLUP")
      )
    },
    {
      lazyGas::compareAssoc(
        object = lg,
        methods = c("glm", "rrBLUP"),
        source = "peakcall",
        phenotypes = ctx$pheno_name,
        store = FALSE
      )
    },
    .package = "lazyGas"
  )

  expect_true(is.data.frame(cmp))
  expect_true("P_glm" %in% names(cmp))
  expect_false("P_rrBLUP" %in% names(cmp))
  expect_equal(attr(cmp, "methods_run"), "glm")
  expect_equal(attr(cmp, "methods_skipped"), "rrBLUP")
})

test_that(".compare_resolve_methods keeps rrBLUP when installed", {
  skip_if_not_installed("rrBLUP")
  res <- lazyGas:::.compare_resolve_methods(c("glm", "rrBLUP"))
  expect_equal(res$run, c("glm", "rrBLUP"))
  expect_equal(res$skipped, character())
})

test_that(".compare_resolve_methods warns and skips missing rrBLUP", {
  skip_if(requireNamespace("rrBLUP", quietly = TRUE))
  expect_warning(
    res <- lazyGas:::.compare_resolve_methods(c("glm", "rrBLUP")),
    "rrBLUP"
  )
  expect_equal(res$run, "glm")
  expect_equal(res$skipped, "rrBLUP")
})

test_that("compareAssoc can include rrBLUP when installed", {
  skip_if_not_installed("GBScleanR")
  skip_if_not_installed("arrow")
  skip_if_not_installed("gaston")
  skip_if_not_installed("rrBLUP")
  skip_if_not_installed("rtracklayer")

  ctx <- .run_sample_pipeline(pheno_name = "compare_rr", limit_peakcall = 2L)
  lg <- ctx$lg
  on.exit(.close_lg(lg), add = TRUE)

  cmp <- lazyGas::compareAssoc(
    object = lg,
    methods = c("glm", "rrBLUP"),
    source = "recalc",
    phenotypes = ctx$pheno_name,
    store = FALSE
  )

  expect_true("P_rrBLUP" %in% names(cmp))
  expect_true(any(is.finite(cmp$P_rrBLUP), na.rm = TRUE))
  expect_true("rrBLUP" %in% attr(cmp, "methods_run"))
})
