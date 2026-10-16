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

test_that("runPeakDebateV1 offline fills deferred texts without LLM", {
  rp <- data.frame(
    Gene_ID = c("Os01g0000010", "Os01g0000020"),
    rank_within_peak = 1:2,
    composite_score = c(0.9, 0.7),
    score_snpeff = c(0.5, 0.4),
    score_gwas_dist = c(0.3, 0.2),
    score_gwas_peak = c(0.2, 0.1),
    score_annotation = c(0.1, 0.1),
    stringsAsFactors = FALSE
  )
  pkt <- buildPeakDebateV1(rp)
  expect_true(isTRUE(pkt$ok))
  out <- runPeakDebateV1(pkt, use_llm = FALSE, llm = NULL)
  expect_false(isTRUE(out$llm_ran))
  expect_equal(out$llm_calls, 0L)
  expect_match(out$recommend_text, "deferred")
  expect_match(out$critique_text, "deferred")
  expect_match(out$judge_text, "deferred")
  expect_true(is.list(out$grounding))
  html <- formatPeakDebateHtml(out)
  expect_match(html, "Peak debate")
  expect_match(html, "deferred")
})

test_that("runPeakDebateV1 with mock llmChat does three sequential calls", {
  rp <- data.frame(
    Gene_ID = c("Os01g0000010", "Os01g0000020"),
    rank_within_peak = 1:2,
    composite_score = c(0.9, 0.7),
    stringsAsFactors = FALSE
  )
  pkt <- buildPeakDebateV1(rp)
  n <- 0L
  testthat::local_mocked_bindings(
    llmChat = function(messages, model, base_url, json_mode = TRUE, timeout = 600) {
      n <<- n + 1L
      roles <- c("recommend", "critique", "judge")
      role <- roles[min(n, 3L)]
      jsonlite::toJSON(
        list(text = paste0(role, " ok for Os01g0000010")),
        auto_unbox = TRUE
      )
    },
    .package = "lazyGas"
  )
  out <- runPeakDebateV1(
    pkt,
    use_llm = TRUE,
    llm = list(model = "mock", base_url = "http://127.0.0.1:9")
  )
  expect_true(isTRUE(out$llm_ran))
  expect_equal(out$llm_calls, 3L)
  expect_match(out$recommend_text, "recommend ok")
  expect_match(out$critique_text, "critique ok")
  expect_match(out$judge_text, "judge ok")
  expect_equal(out$grounding$n_violations, 0L)
})
