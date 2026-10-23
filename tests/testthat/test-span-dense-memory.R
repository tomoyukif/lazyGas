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

test_that("debate packet keeps every ranked gene", {
  rp <- data.frame(
    Gene_ID = c("Os01g0000030", "Os01g0000010", "Os01g0000020"),
    composite_score = c(0.2, 0.9, 0.7),
    stringsAsFactors = FALSE
  )
  pkt <- buildPeakDebateV1(rp)
  ids <- vapply(pkt$code_facts$candidates, `[[`, character(1L), "Gene_ID")
  expect_identical(ids, c("Os01g0000010", "Os01g0000020", "Os01g0000030"))
  v <- debateJudgeGroundingViolations(
    "Os01g0000030 remains in the comparison.",
    pkt$code_facts
  )
  expect_false("Os01g0000030" %in% v$bad_genes)
  expect_false(grepl("composite_score", pkt$recommend_prompt$user, fixed = TRUE))
  expect_match(pkt$recommend_prompt$user, "Os01g0000030", fixed = TRUE)
})

test_that("debate compares interpretation text and ignores scores and claims", {
  rp <- data.frame(
    Gene_ID = c("Os01g0000010", "Os01g0000020"),
    rank_within_peak = 1:2,
    composite_score = c(0.9, 0.7),
    score_snpeff = c(1, 0),
    stringsAsFactors = FALSE
  )
  interp <- c(
    Os01g0000010 = "Channels agree on starch synthesis in endosperm.",
    Os01g0000020 = "Support for the scanned trait is missing."
  )
  pkt <- buildPeakDebateV1(
    rp,
    reinterpret_peak = list(champions = data.frame(Gene_ID = "Os01g0000020")),
    claim_table = data.frame(Gene_ID = "Os01g0000010", claim = "secret_claim"),
    interpretations = interp
  )
  user <- pkt$recommend_prompt$user
  expect_match(user, "starch synthesis in endosperm", fixed = TRUE)
  expect_false(grepl("composite_score", user, fixed = TRUE))
  expect_false(grepl("score_snpeff", user, fixed = TRUE))
  expect_false(grepl("secret_claim", user, fixed = TRUE))
  expect_false(grepl("champions", user, fixed = TRUE))
  expect_match(pkt$recommend_prompt$system, "not a determination of the causal gene")
  expect_match(pkt$critique_prompt$user, "contradiction or a weak point", fixed = TRUE)
  expect_match(pkt$judge_prompt$user, "too close to call", fixed = TRUE)
  ok <- debateJudgeGroundingViolations(
    "Os01g0000010 is the priority candidate.",
    pkt$code_facts
  )
  expect_equal(ok$n_violations, 0L)
  bad <- debateJudgeGroundingViolations(
    "Os01g0000010 has PIP 0.99",
    pkt$code_facts
  )
  expect_true("0.99" %in% bad$bad_numbers)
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

test_that("runPeakDebateV1 errors without llm settings", {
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
  expect_length(pkt$code_facts$candidates, 2L)
  expect_identical(pkt$code_facts$A$Gene_ID, "Os01g0000010")
  expect_identical(pkt$code_facts$B$Gene_ID, "Os01g0000020")
  expect_error(runPeakDebateV1(pkt, llm = NULL), "requires llm")
  expect_error(runPeakDebateV1(pkt, llm = list()), "requires llm")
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
    llm = list(model = "mock", base_url = "http://127.0.0.1:9")
  )
  expect_true(isTRUE(out$llm_ran))
  expect_equal(out$llm_calls, 3L)
  expect_match(out$recommend_text, "recommend ok")
  expect_match(out$critique_text, "critique ok")
  expect_match(out$judge_text, "judge ok")
  expect_equal(out$grounding$n_violations, 0L)
  html <- formatPeakDebateHtml(out)
  expect_match(html, "Peak debate")
})
