test_that("assignPlausibilityLabel is deterministic and follows v1 rules", {
  cfg <- loadPlausibilityConfig()
  expect_equal(cfg$version, "1")

  empty <- assignPlausibilityLabel(list(), cfg = cfg)
  expect_equal(empty, "insufficient_evidence")

  strong <- assignPlausibilityLabel(
    list(
      score_snpeff = 1,
      score_gwas_dist = 0.9,
      score_gwas_peak = 0.2,
      rank_within_peak = 2,
      score_annotation = 0
    ),
    active_sources = c("snpeff", "gwas_dist", "gwas_peak"),
    cfg = cfg
  )
  expect_equal(strong, "strong_candidate")

  # Same input twice
  expect_equal(
    assignPlausibilityLabel(
      list(score_snpeff = 1, score_gwas_dist = 0.9, rank_within_peak = 2),
      cfg = cfg
    ),
    assignPlausibilityLabel(
      list(score_snpeff = 1, score_gwas_dist = 0.9, rank_within_peak = 2),
      cfg = cfg
    )
  )

  # strong_candidate is not implied by composite rank alone
  top_only <- assignPlausibilityLabel(
    list(
      score_snpeff = 0,
      score_gwas_dist = 0.1,
      score_gwas_peak = 0.1,
      rank_within_peak = 1,
      composite_score = 0.99
    ),
    cfg = cfg
  )
  expect_false(identical(top_only, "strong_candidate"))

  # annotation ignored when not active
  no_ann <- assignPlausibilityLabel(
    list(
      score_snpeff = 0.5,
      score_gwas_dist = 0.8,
      score_annotation = 1
    ),
    active_sources = c("snpeff", "gwas_dist", "gwas_peak"),
    cfg = cfg
  )
  with_ann <- assignPlausibilityLabel(
    list(
      score_snpeff = 0,
      score_gwas_dist = 0.8,
      score_annotation = 0.6
    ),
    active_sources = c("snpeff", "gwas_dist", "gwas_peak", "annotation"),
    cfg = cfg
  )
  expect_equal(no_ann, "plausible")
  expect_equal(with_ann, "plausible")
})

test_that("hypothesis cards carry evidence_refs or empty_reason (idea 6)", {
  ranked <- data.frame(
    peak_ID = 1L,
    Gene_ID = c("G1", "G2"),
    dist2peak = c(10, 500),
    HIGH = c(1, 0),
    MODERATE = c(0, 0),
    score_annotation = c(0.1, 0.8),
    score_snpeff = c(1, 0),
    score_gwas_dist = c(0.9, 0.2),
    score_gwas_peak = c(0.5, 0.1),
    score_expression = c(0, 0),
    composite_score = c(0.8, 0.4),
    stringsAsFactors = FALSE
  )
  ri <- reinterpretPeakCandidates(
    ranked,
    query = "test trait",
    views = c("proximity", "function", "impact", "expression", "composite")
  )
  ch <- ri$peaks[["1"]]$champions
  expect_true(all(c("evidence_refs", "empty_reason") %in% names(ch)))
  # expression empty -> empty_reason
  ex <- ch[ch$view == "expression", , drop = FALSE]
  expect_equal(nrow(ex), 1L)
  expect_true(is.na(ex$Gene_ID) || !nzchar(as.character(ex$Gene_ID)))
  expect_true(nzchar(as.character(ex$empty_reason)))
  # proximity filled -> evidence_refs
  pr <- ch[ch$view == "proximity", , drop = FALSE]
  expect_true(nzchar(as.character(pr$evidence_refs)))
  cov <- hypothesisCardEvidenceCoverage(ri)
  expect_true(is.finite(cov) && cov >= 1)

  html <- formatPeakReinterpretation(ri, peak_id = 1L, format = "html")
  expect_true(grepl("evidence / empty", html, fixed = TRUE))
  expect_true(grepl("lazygas-empty-reason", html, fixed = TRUE) ||
                grepl("evidence-gene-", html, fixed = TRUE))
})
