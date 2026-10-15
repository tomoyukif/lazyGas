test_that("span grounding keeps substring claims only", {
  spans <- splitEvidenceSpans("Waxy synthesizes amylose in endosperm. Other note.")
  g <- groundClaimsToSpans(
    c("Waxy synthesizes amylose in endosperm", "Totally invented pathway XYZ"),
    spans
  )
  expect_true(length(g$kept) >= 1L)
  expect_true(length(g$discarded) >= 1L)
  expect_true(isTRUE(g$zero_hit) || g$span_hit_rate < 1)
})

test_that("dense filter can return zero keeps below threshold", {
  cand <- data.frame(
    phrase = c("flowering time", "protein family putative"),
    similarity = c(0.2, 0.1),
    stringsAsFactors = FALSE
  )
  out <- filterDenseQueryCandidates(cand, "heading date", similarity_threshold = 0.55)
  expect_equal(length(out$kept), 0L)
  expect_equal(out$stage_counts[["after_threshold"]], 0L)
})

test_that("trait memory never adds sources", {
  mem <- list(
    enabled = TRUE,
    weight_nudge_max = 0.05,
    entries = list(list(
      trait_class = "leaf",
      preferred_sources = c("annotation", "expression")
    ))
  )
  w <- c(snpeff = 0.5, gwas_dist = 0.25, gwas_peak = 0.25)
  out <- applyTraitMemoryPrior(
    w, sources = c("snpeff", "gwas_dist", "gwas_peak"),
    memory = mem, trait_class = "leaf"
  )
  expect_equal(out$sources, c("snpeff", "gwas_dist", "gwas_peak"))
  expect_false("annotation" %in% out$sources)
})

test_that("debate grounding counts invented genes", {
  facts <- list(
    A = list(Gene_ID = "Os01g0000010", rank_within_peak = 1, composite_score = 0.5),
    B = list(Gene_ID = "Os01g0000020", rank_within_peak = 2, composite_score = 0.4)
  )
  v <- debateJudgeGroundingViolations(
    "Os01g0000010 is better than Os99g9999999",
    facts
  )
  expect_true(v$n_violations >= 1L)
  expect_true("Os99g9999999" %in% v$bad_genes)
})
