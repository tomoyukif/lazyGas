test_that("quality gate splits sentences and flags ungrounded numbers without template", {
  text <- "Gene A has score 9.99. This sentence is fine."
  allow <- c(1, 2, 3)
  # no LLM: rewrite skipped; sentence kept with needs_review
  out <- .e_quality_gate_check(
    llm = NULL,
    text = text,
    allow = allow,
    return_key = "interpretation",
    payload = list(),
    check_nli = FALSE
  )
  expect_true(isTRUE(out$needs_review))
  expect_true(grepl("9.99", out$text, fixed = TRUE))
  expect_true("ungrounded_number" %in% unlist(lapply(out$review_reasons, `[[`, "reasons")))

  html <- .eqg_mark_needs_review_html(out$text, out$review_reasons)
  expect_true(grepl("要確認", html, fixed = TRUE))
})

test_that("quality gate passes when numbers are allowed", {
  out <- .e_quality_gate_check(
    llm = NULL,
    text = "Distance is 100 bp from the lead.",
    allow = c(100),
    return_key = "gwas",
    check_nli = FALSE
  )
  expect_false(isTRUE(out$needs_review))
  expect_true(isTRUE(out$ok))
})
