# Phase D: span grounding (E1), GO/KEGG narrative enrichment, column self-consistency

# ---- D1 span grounding -----------------------------------------------------

test_that("span candidates get S-ids and normalized quote matching", {
  spans <- splitEvidenceSpans(c(
    "Encodes granule-bound starch synthase. Mutations reduce amylose content.",
    "Expressed in endosperm."
  ))
  expect_length(spans, 3L)
  expect_identical(lazyGas:::.span_ids(spans), c("S1", "S2", "S3"))

  m <- lazyGas:::.span_match_quote("MUTATIONS reduce  amylose content", spans)
  expect_true(m$matched)
  expect_identical(m$span_id, "S2")

  # punctuation / case insensitive
  m2 <- lazyGas:::.span_match_quote("granule bound starch synthase", spans)
  expect_true(m2$matched)
  expect_identical(m2$span_id, "S1")

  # declared span id is honoured, a wrong one is corrected
  m3 <- lazyGas:::.span_match_quote("amylose content", spans, span_id = "S3")
  expect_true(m3$matched)
  expect_identical(m3$span_id, "S2")
  expect_true(m3$id_corrected)

  expect_false(lazyGas:::.span_match_quote("invented pathway XYZ", spans)$matched)
  expect_identical(
    lazyGas:::.span_match_quote("invented pathway XYZ", spans)$reason,
    "quote_not_in_text"
  )
  expect_identical(lazyGas:::.span_match_quote("", spans)$reason, "no_quote")
  expect_identical(lazyGas:::.span_match_quote("a", spans)$reason, "quote_too_short")
  expect_identical(
    lazyGas:::.span_match_quote("amylose", character())$reason, "no_span"
  )
})

test_that("claims without an original-text span are discarded", {
  spans <- splitEvidenceSpans(
    "Encodes granule-bound starch synthase. Mutations reduce amylose content."
  )
  claims <- list(
    list(claim = "Starch synthase gene.", quote = "granule-bound starch synthase",
         span_id = "S1"),
    list(claim = "Controls drought tolerance.", quote = "confers drought tolerance",
         span_id = "S2"),
    list(claim = "Influences amylose.", quote = "", span_id = NA_character_),
    list(claim = "Unrelated words entirely.", quote = "granule-bound starch synthase",
         span_id = "S1")
  )
  g <- lazyGas:::.span_ground_claims(claims, spans)
  expect_equal(g$n_claims, 4L)
  expect_equal(g$n_kept, 1L)
  expect_identical(g$kept[[1L]]$span_id, "S1")
  reasons <- vapply(g$discarded, function(d) d$reason, character(1L))
  expect_setequal(reasons, c("quote_not_in_text", "no_quote", "no_token_overlap"))
  expect_identical(g$status, "partial")
  expect_equal(g$span_match_rate, 0.25)

  g_all <- lazyGas:::.span_ground_claims(claims[1L], spans)
  expect_identical(g_all$status, "grounded")
  expect_equal(g_all$span_match_rate, 1)

  g_none <- lazyGas:::.span_ground_claims(claims[2L], spans)
  expect_identical(g_none$status, "ungrounded")
  expect_equal(g_none$n_kept, 0L)
  expect_true(is.finite(g_none$span_match_rate))
  expect_equal(g_none$span_match_rate, 0)
})

test_that("zero-hit behavior: no span / no claims are explicit statuses", {
  claim <- list(list(claim = "Starch synthase.", quote = "starch synthase"))
  g0 <- lazyGas:::.span_ground_claims(claim, character())
  expect_identical(g0$status, "no_span")
  expect_equal(g0$n_kept, 0L)
  expect_identical(
    vapply(g0$discarded, function(d) d$reason, character(1L)), "no_span"
  )
  expect_identical(
    lazyGas:::.span_ground_claims(list(), "Some text here.")$status, "no_claims"
  )
  expect_match(lazyGas:::.span_ungrounded_text("G1", "no_span"), "no span")
  expect_match(lazyGas:::.span_ungrounded_text("G1", "ungrounded"), "Ungrounded")
})

test_that("claims with numbers outside the allowlist are discarded", {
  spans <- "Reduces amylose by 20 percent in endosperm."
  claims <- list(
    list(claim = "Reduces amylose by 20 percent.", quote = "Reduces amylose by 20 percent"),
    list(claim = "Reduces amylose by 35 percent.", quote = "Reduces amylose by 20 percent")
  )
  g <- lazyGas:::.span_ground_claims(claims, spans, allow_numbers = c(20))
  expect_equal(g$n_kept, 1L)
  expect_identical(g$discarded[[1L]]$reason, "ungrounded_number")
})

test_that("claims JSON parsing distinguishes missing from empty claims", {
  expect_null(lazyGas:::.span_parse_claims('{"keywords":"x"}'))
  expect_null(lazyGas:::.span_parse_claims("not json"))
  expect_identical(lazyGas:::.span_parse_claims('{"claims":[]}'), list())
  cl <- lazyGas:::.span_parse_claims(
    '{"claims":[{"span_id":"S1","quote":"starch synthase","claim":"Enzyme."}]}'
  )
  expect_identical(cl[[1L]]$span_id, "S1")
  expect_identical(cl[[1L]]$quote, "starch synthase")
})

test_that("E1 payload records span candidates; LLM failure -> template fallback", {
  llm <- list(model = "m", base_url = "http://127.0.0.1:9")
  testthat::local_mocked_bindings(
    llmChat = function(...) stop("mock llm down", call. = FALSE),
    .package = "lazyGas"
  )
  p <- lazyGas:::.e1_build_payload(
    gene_id = "G1",
    trait_text = "amylose",
    free_text = "Encodes starch synthase. Unrelated sentence here.",
    keyword_details = list(
      matched_keywords = "starch synthase",
      matched_synonym = list(), matched_related = list(),
      unmatched_keywords = character(), matched_context = character()
    )
  )
  expect_equal(p$n_spans, 2L)
  expect_identical(p$span_status, "candidates_recorded")
  expect_identical(p$span_candidates[[1L]]$span_id, "S1")
  expect_identical(p$matched_span_ids, "S1")

  res <- lazyGas:::.e_call_source(
    "keywords", "G1", p, "sys", "user", "keywords", llm = llm
  )
  expect_false(isTRUE(res$ok))
  g <- lazyGas:::.e1_apply_span_grounding(res, p)
  expect_identical(g$result$grounding$status, "template_fallback")
  expect_equal(g$meta$n_spans, 2L)
  expect_equal(g$meta$n_claims, 0L)

  p0 <- lazyGas:::.e1_build_payload("G2", free_text = character())
  expect_identical(p0$span_status, "no_span")
  res0 <- lazyGas:::.e_call_source(
    "keywords", "G2", p0, "sys", "user", "keywords", llm = llm
  )
  g0 <- lazyGas:::.e1_apply_span_grounding(res0, p0)
  expect_identical(g0$result$grounding$status, "no_span")
})

test_that(".e_call_source errors without llm settings", {
  p <- lazyGas:::.e1_build_payload("G1", free_text = "Encodes starch synthase.")
  expect_error(
    lazyGas:::.e_call_source(
      "keywords", "G1", p, "sys", "user", "keywords", llm = NULL
    ),
    "requires llm"
  )
})

test_that("E1 grounding rewrites / marks LLM results (no extra LLM call)", {
  p <- lazyGas:::.e1_build_payload(
    gene_id = "G1", trait_text = "amylose",
    free_text = "Encodes granule-bound starch synthase. Mutations reduce amylose content.",
    keyword_details = list(matched_keywords = "amylose")
  )
  mk <- function(claims) {
    list(
      gene_id = "G1", source = "keywords", ok = TRUE,
      text = "LLM prose that may mention anything.",
      raw = jsonlite::toJSON(
        list(keywords = "LLM prose that may mention anything.", claims = claims),
        auto_unbox = TRUE
      )
    )
  }
  good <- list(span_id = "S1", quote = "granule-bound starch synthase",
               claim = "Encodes a starch synthase")
  bad <- list(span_id = "S2", quote = "confers drought tolerance",
              claim = "Confers drought tolerance")

  g_all <- lazyGas:::.e1_apply_span_grounding(mk(list(good)), p)
  expect_identical(g_all$result$grounding$status, "grounded")
  expect_identical(g_all$result$text, "LLM prose that may mention anything.")

  g_part <- lazyGas:::.e1_apply_span_grounding(mk(list(good, bad)), p)
  expect_identical(g_part$result$grounding$status, "partial")
  expect_identical(g_part$result$text, "Encodes a starch synthase.")
  expect_length(g_part$result$claims_discarded, 1L)
  expect_equal(g_part$meta$n_discarded, 1L)

  g_none <- lazyGas:::.e1_apply_span_grounding(mk(list(bad)), p)
  expect_identical(g_none$result$grounding$status, "annotation_summary")
  expect_match(g_none$result$text, "granule-bound starch synthase")
  expect_false(grepl("Ungrounded", g_none$result$text))

  res_old <- mk(list())
  res_old$raw <- '{"keywords":"old schema prose"}'
  g_old <- lazyGas:::.e1_apply_span_grounding(res_old, p)
  expect_identical(g_old$result$grounding$status, "claims_missing")
  expect_identical(g_old$result$text, "LLM prose that may mention anything.")

  html <- lazyGas:::.e1_grounding_note_html(list(status = "ungrounded"))
  expect_match(html, "Ungrounded")
  expect_identical(lazyGas:::.e1_grounding_note_html(g_none$result$grounding), "")
  expect_identical(lazyGas:::.e1_grounding_note_html(g_all$result$grounding), "")
})

test_that("E1 keeps the annotation description when no phenotype keyword matches", {
  p <- lazyGas:::.e1_build_payload(
    gene_id = "LOC_Os01g57800",
    trait_text = "heading date",
    free_text = "retrotransposon protein, putative, Ty3-gypsy subclass, expressed.",
    keyword_details = list(matched_keywords = character())
  )
  pr <- lazyGas:::.e1_prompts(p)
  expect_match(pr$system, "even when no phenotype keyword matched")
  res <- list(
    gene_id = "LOC_Os01g57800", source = "keywords", ok = TRUE,
    text = "Ungrounded placeholder.",
    raw = '{"keywords":"","claims":[]}'
  )
  g <- lazyGas:::.e1_apply_span_grounding(res, p)
  expect_identical(g$result$grounding$status, "annotation_summary")
  expect_match(g$result$text, "retrotransposon")
  expect_match(g$result$text, "No phenotype keyword matched")
})

test_that("E1 LLM call parses claims from the same single call", {
  withr::local_options(list(lazygas.eqg_nli = FALSE))
  n_calls <- 0L
  testthat::local_mocked_bindings(
    llmChat = function(...) {
      n_calls <<- n_calls + 1L
      jsonlite::toJSON(list(
        keywords = "Encodes a starch synthase.",
        claims = list(
          list(span_id = "S1", quote = "granule-bound starch synthase",
               claim = "Encodes a starch synthase"),
          list(span_id = "S1", quote = "totally invented text",
               claim = "Invented")
        )
      ), auto_unbox = TRUE)
    },
    .package = "lazyGas"
  )
  p <- lazyGas:::.e1_build_payload(
    gene_id = "G1", trait_text = "amylose",
    free_text = "Encodes granule-bound starch synthase.",
    keyword_details = list(matched_keywords = "starch")
  )
  pr <- lazyGas:::.e1_prompts(p)
  res <- lazyGas:::.e_call_source(
    "keywords", "G1", p, pr$system, pr$user, pr$return_key,
    llm = list(model = "m", base_url = "http://127.0.0.1:9")
  )
  g <- lazyGas:::.e1_apply_span_grounding(res, p)
  expect_equal(n_calls, 1L)
  expect_identical(g$result$grounding$status, "partial")
  expect_equal(g$meta$n_kept, 1L)
})

test_that("span aggregate gives M1 span_match_rate", {
  metas <- list(
    lazyGas:::.span_gene_meta("grounded", 2L, list(n_claims = 2L, n_kept = 2L, n_discarded = 0L)),
    lazyGas:::.span_gene_meta(
      "partial", 3L,
      list(
        n_claims = 2L, n_kept = 1L, n_discarded = 1L,
        discarded = list(list(reason = "quote_not_in_text"))
      )
    ),
    lazyGas:::.span_gene_meta("no_span", 0L),
    NULL
  )
  agg <- lazyGas:::.span_grounding_aggregate(metas)
  expect_equal(agg$n_genes, 3L)
  expect_equal(agg$n_claims, 4L)
  expect_equal(agg$n_claims_kept, 3L)
  expect_equal(agg$span_match_rate, 0.75)
  expect_equal(agg$n_genes_no_span, 1L)
  expect_equal(agg$discard_reasons$quote_not_in_text, 1L)
  expect_true(is.na(lazyGas:::.span_grounding_aggregate(list())$span_match_rate))
})

# ---- D2 GO/KEGG narrative enrichment ---------------------------------------

.write_test_obo <- function() {
  obo <- tempfile(fileext = ".obo")
  writeLines(c(
    "format-version: 1.2",
    "",
    "[Term]", "id: GO:0008150", "name: biological_process", "",
    "[Term]", "id: GO:0008152", "name: metabolic process",
    "is_a: GO:0008150 ! biological_process", "",
    "[Term]", "id: GO:0005982", "name: starch metabolic process",
    "is_a: GO:0008152 ! metabolic process", "",
    "[Term]", "id: GO:0019252", "name: starch biosynthetic process",
    "is_a: GO:0005982 ! starch metabolic process", "",
    "[Term]", "id: GO:0003844", "name: 1,4-alpha-glucan branching enzyme activity",
    "relationship: part_of GO:0019252 ! starch biosynthetic process", "",
    "[Typedef]", "id: part_of", "name: part of"
  ), obo)
  obo
}

test_that("GO OBO graph parses parents and respects the hop limit", {
  obo <- .write_test_obo()
  on.exit(unlink(obo), add = TRUE)
  g <- lazyGas:::.go_obo_graph(obo)
  expect_identical(unname(g$names[["GO:0019252"]]), "starch biosynthetic process")
  expect_identical(g$parents[["GO:0019252"]], "GO:0005982")

  a1 <- lazyGas:::.go_ancestors("GO:0019252", g, max_hops = 1L)
  expect_identical(a1$ancestor, "GO:0005982")
  a2 <- lazyGas:::.go_ancestors("GO:0019252", g, max_hops = 2L)
  expect_setequal(a2$ancestor, c("GO:0005982", "GO:0008152"))
  expect_equal(max(a2$hops), 2L)
  expect_equal(nrow(lazyGas:::.go_ancestors("GO:0019252", g, max_hops = 0L)), 0L)
  expect_false("GO:0019252" %in% a2$ancestor)
})

test_that("trait overlap is a simple code-computed token score", {
  ov <- lazyGas:::.trait_overlap(
    c("starch biosynthetic process", "metabolic process"), "starch content"
  )
  expect_equal(ov$score, 1)
  expect_identical(ov$band, "high")
  ov0 <- lazyGas:::.trait_overlap("lipid transport", "starch content")
  expect_equal(ov0$score, 0)
  expect_identical(ov0$band, "none")
  expect_true(is.na(lazyGas:::.trait_overlap("x", "")$score))
})

test_that("GO enrichment expands ancestors, flags generic terms, stays narrative", {
  obo <- .write_test_obo()
  cache <- tempfile("go_cache_")
  dir.create(cache)
  on.exit(unlink(c(obo, cache), recursive = TRUE), add = TRUE)

  p5 <- lazyGas:::.e5_build_payload(
    "G1", "Waxy",
    ann_row = list(GO = "GO:0019252; GO:0003844"),
    go_cols = "GO",
    cache_dir = cache, obo_path = obo, download = FALSE,
    trait_text = "starch content", hops = 2L
  )
  expect_true(all(c("GO:0019252", "GO:0003844") %in% p5$go_ids))
  anc_ids <- vapply(p5$ancestor_terms, function(a) a$go_id, character(1L))
  expect_true("GO:0005982" %in% anc_ids)
  # generic terms are counted (M14) but not narrated
  expect_false("GO:0008152" %in% anc_ids)
  expect_false("GO:0008150" %in% anc_ids)
  expect_true(p5$trait_overlap$score_direct > 0)
  meta <- p5$enrichment_meta
  expect_identical(meta$expansion, "ok")
  expect_equal(meta$hop_limit, 2L)
  expect_true(meta$n_generic >= 1L)
  expect_true(meta$hop_max <= 2L)

  # prompt never carries metadata; ranking tables are untouched by design
  pr <- lazyGas:::.e5_prompts(p5)
  expect_false(grepl("enrichment_meta", pr$user, fixed = TRUE))
  expect_match(pr$system, "never say", ignore.case = TRUE)
  expect_false(any(grepl("composite", names(p5), fixed = TRUE)))

  agg <- lazyGas:::.go_kegg_enrichment_aggregate(list(meta, NULL), list(), hops = 2L)
  expect_false(agg$ranking_channel)
  expect_equal(agg$go_n_genes_expanded, 1L)
  expect_equal(agg$go_n_ancestors, meta$n_ancestors)
  expect_equal(agg$go_generic_hit_rate, meta$n_generic / meta$n_ancestors)
  expect_equal(agg$go_mean_hops_used, meta$hop_sum / meta$n_ancestors)
})

test_that("GO enrichment skips gracefully without OBO and keeps IDs as-is", {
  cache <- tempfile("go_cache_")
  dir.create(cache)
  on.exit(unlink(cache, recursive = TRUE), add = TRUE)
  p5 <- lazyGas:::.e5_build_payload(
    "G1",
    ann_row = list(GO = "GO:0000002; starch binding"),
    go_cols = "GO",
    cache_dir = cache, download = FALSE,
    trait_text = "starch content"
  )
  expect_identical(p5$go_ids, "GO:0000002")
  expect_null(p5$ancestor_terms)
  expect_identical(p5$enrichment_meta$expansion, "skipped_no_obo")
  expect_equal(p5$enrichment_meta$n_ancestors, 0L)
  expect_identical(p5$terms, "starch binding")

  agg <- lazyGas:::.go_kegg_enrichment_aggregate(list(p5$enrichment_meta))
  expect_equal(agg$go_n_genes_skipped_no_obo, 1L)
  expect_true(is.na(agg$go_generic_hit_rate))
})

test_that(".go_obo_file uses local path and skips download when asked", {
  obo <- .write_test_obo()
  cache <- tempfile("go_cache_")
  dir.create(cache)
  on.exit(unlink(c(obo, cache), recursive = TRUE), add = TRUE)

  expect_identical(
    normalizePath(lazyGas:::.go_obo_file(cache_dir = cache, obo_path = obo, download = FALSE)),
    normalizePath(obo)
  )
  expect_null(lazyGas:::.go_obo_file(cache_dir = cache, download = FALSE))

  # rds-only name cache must not block ancestor expansion when OBO is provided
  # via cache after copy (simulates download landing go-basic.obo)
  file.copy(obo, file.path(cache, "go-basic.obo"))
  expect_true(file.exists(file.path(cache, "go-basic.obo")))
  got <- lazyGas:::.go_obo_file(cache_dir = cache, download = FALSE)
  expect_identical(normalizePath(got), normalizePath(file.path(cache, "go-basic.obo")))
})

test_that("KEGG narrative adds overlap only (no hierarchy)", {
  maps <- list(
    pathway = c(map00500 = "Starch and sucrose metabolism"),
    ko = character(), enzyme = character()
  )
  entries <- lazyGas:::.e6_resolve_entries("map00500", maps = maps, download = FALSE)
  expect_length(entries, 1L)
  enr <- lazyGas:::.kegg_enrich_narrative(
    vapply(entries, function(e) e$name, character(1L)), "map00500", "starch content"
  )
  expect_equal(enr$trait_overlap$score_direct, 1)
  expect_identical(enr$meta$expansion, "not_available_no_hierarchy")
})

test_that("explore config carries default GO hop limit 2", {
  skip_if_not_installed("yaml")
  wd <- tempfile("lazygas_d_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  writeLazyGasExploreConfig(wd, mapping_mode = "gwas")
  expect_equal(readLazyGasExploreConfig(wd)$go_ancestor_hops, 2)
  expect_equal(lazyGas:::.GO_ANCESTOR_HOPS_DEFAULT, 2L)
})

# ---- D3 column classification self-consistency ------------------------------

test_that("majority vote, tie-break and low-confidence flags", {
  m <- rbind(
    c("go", "free_description", "other"),
    c("go", "free_description", "numeric"),
    c("go", "other", "other")
  )
  v <- lazyGas:::.e0_majority_vote(m)
  expect_identical(v$class, c("go", "free_description", "other"))
  expect_equal(v$agreement, c(1, 2 / 3, 2 / 3))
  expect_identical(v$low_confidence, c(FALSE, FALSE, FALSE))
  expect_identical(v$votes[2L], "free_description:2|other:1")

  # 1-1-1 split: sample 1 wins the tie, flagged low confidence
  split <- lazyGas:::.e0_majority_vote(rbind("go", "kegg", "other"))
  expect_identical(split$class, "go")
  expect_equal(split$agreement, 1 / 3)
  expect_true(split$low_confidence)
})

test_that("classifyAnnColumns runs N samples, votes, and records agreement", {
  calls <- 0L
  temps <- list()
  answers <- list(
    c("free_description", "go", "kegg"),
    c("free_description", "go", "other"),
    c("free_description", "kegg", "numeric")
  )
  testthat::local_mocked_bindings(
    llmHealthCheck = function(...) TRUE,
    .e0_llm_classify_columns = function(cols, llm, allowed, temperature = NULL) {
      calls <<- calls + 1L
      temps[[calls]] <<- temperature
      answers[[calls]]
    },
    .package = "lazyGas"
  )
  ann <- data.frame(Desc = "x", GO = "y", Path = "z", stringsAsFactors = FALSE)
  map <- classifyAnnColumns(
    ann, llm = list(model = "m", base_url = "http://127.0.0.1:9"),
    n_consistency = 3L, temperature = 0.4
  )
  expect_equal(calls, 3L)
  expect_true(all(vapply(temps, function(t) identical(t, 0.4), logical(1L))))
  expect_identical(map$class, c("free_description", "go", "kegg"))
  expect_equal(map$agreement, c(1, 2 / 3, 1 / 3))
  expect_identical(map$low_confidence, c(FALSE, FALSE, TRUE))

  meta <- lazyGas:::.ann_column_map_meta(map)
  expect_identical(meta$self_consistency, "ok")
  expect_equal(meta$n_samples, 3L)
  expect_equal(meta$column_agreement_rate, 1 / 3)
  expect_identical(unlist(meta$low_confidence_columns), "Path")
  expect_equal(meta$low_confidence_rate, 1 / 3)
  expect_equal(meta$agreement_mean, mean(c(1, 2 / 3, 1 / 3)))

  # user override wins and clears the low-confidence flag
  calls <- 0L
  map2 <- classifyAnnColumns(
    ann, llm = list(model = "m", base_url = "http://127.0.0.1:9"),
    overrides = c(Path = "kegg")
  )
  expect_identical(map2$class[3L], "kegg")
  expect_false(map2$low_confidence[3L])
  expect_identical(map2$note[3L], "user override")
})

test_that("n_consistency = 1 behaves like a single classify call", {
  calls <- 0L
  testthat::local_mocked_bindings(
    llmHealthCheck = function(...) TRUE,
    .e0_llm_classify_columns = function(cols, llm, allowed, temperature = NULL) {
      calls <<- calls + 1L
      expect_null(temperature)
      c("go", "other")
    },
    .package = "lazyGas"
  )
  map <- classifyAnnColumns(
    data.frame(GO = "a", X = "b"),
    llm = list(model = "m"), n_consistency = 1L
  )
  expect_equal(calls, 1L)
  expect_equal(map$agreement, c(1, 1))
  expect_false(any(map$low_confidence))
})

test_that("a failing later sample is tolerated; a failing first sample errors", {
  calls <- 0L
  testthat::local_mocked_bindings(
    llmHealthCheck = function(...) TRUE,
    .e0_llm_classify_columns = function(cols, llm, allowed, temperature = NULL) {
      calls <<- calls + 1L
      if (calls == 2L) stop("boom", call. = FALSE)
      c("go", "other")
    },
    .package = "lazyGas"
  )
  map <- classifyAnnColumns(
    data.frame(GO = "a", X = "b"), llm = list(model = "m")
  )
  expect_equal(calls, 3L)
  expect_identical(lazyGas:::.ann_column_map_meta(map)$n_samples, 2L)

  testthat::local_mocked_bindings(
    llmHealthCheck = function(...) TRUE,
    .e0_llm_classify_columns = function(cols, llm, allowed, temperature = NULL) {
      stop("Ann column classify LLM failed: down", call. = FALSE)
    },
    .package = "lazyGas"
  )
  expect_error(
    classifyAnnColumns(data.frame(GO = "a"), llm = list(model = "m")),
    "classify"
  )
})

test_that("classifyAnnColumns errors when the local LLM is unreachable", {
  testthat::local_mocked_bindings(
    llmHealthCheck = function(...) FALSE,
    .package = "lazyGas"
  )
  expect_error(
    classifyAnnColumns(
      data.frame(Desc = "x", GO = "y"),
      llm = list(model = "m", base_url = "http://127.0.0.1:9")
    ),
    "unreachable"
  )
})

test_that("ann column map meta is not_run for NULL; map round-trips", {
  skip_if_not_installed("yaml")
  expect_identical(lazyGas:::.ann_column_map_meta(NULL)$self_consistency, "not_run")

  wd <- tempfile("lazygas_d3_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  voted <- data.frame(
    column = c("A", "B"), class = c("go", "other"), note = c("n", "n"),
    agreement = c(1, 1 / 3), low_confidence = c(FALSE, TRUE),
    votes = c("go:3", "other:1|go:1|kegg:1"), stringsAsFactors = FALSE
  )
  lazyGas:::.write_ann_column_map(wd, voted)
  back <- lazyGas:::.read_ann_column_map(wd)
  expect_equal(back$agreement, voted$agreement, tolerance = 1e-6)
  expect_identical(back$low_confidence, voted$low_confidence)
  expect_identical(lazyGas:::.ann_column_map_meta(back)$low_confidence_columns, list("B"))
  expect_identical(lazyGas:::.e_ann_cols_by_class(back, "go"), "A")
})
