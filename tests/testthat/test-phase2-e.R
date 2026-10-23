test_that("E1 sentence split and payload keys", {
  sents <- lazyGas:::.e_split_sentences(
    c("Encodes GBSSI. Mutations reduce amylose.", "No delimiter cell")
  )
  expect_true(length(sents) >= 3L)
  expect_true(any(grepl("GBSSI", sents)))

  p <- lazyGas:::.e1_build_payload(
    gene_id = "G1",
    name = "Waxy",
    trait_text = "amylose",
    free_text = "Encodes granule-bound starch synthase. Unrelated sentence here.",
    keyword_details = list(
      matched_keywords = "amylose",
      matched_synonym = list(),
      matched_related = list(list(phrase = "starch synthase", from_user = "amylose")),
      unmatched_keywords = character(),
      matched_context = character()
    )
  )
  expect_identical(p$Gene_ID, "G1")
  expect_true(length(p$matched_sentences) >= 1L)
  expect_true(any(grepl("starch synthase", p$matched_sentences, ignore.case = TRUE)))
  pr <- lazyGas:::.e1_prompts(p)
  expect_identical(pr$return_key, "keywords")
})

test_that("E2/E3 payloads and return keys; E3 has no resolution", {
  snp <- data.frame(
    Gene_ID = "G1",
    Annotation_Impact = c("HIGH", "LOW"),
    Annotation = c("stop_gained", "synonymous"),
    stringsAsFactors = FALSE
  )
  p2 <- lazyGas:::.e2_build_payload("G1", "n", snp)
  expect_equal(p2$HIGH, 1L)
  expect_identical(p2$worst_impact, "HIGH")
  pr2 <- lazyGas:::.e2_prompts(p2)
  expect_identical(pr2$return_key, "snpeff")
  expect_false(grepl("domain_overlap", pr2$user, fixed = TRUE))

  cand <- data.frame(
    Gene_ID = "G1", dist2peak = 100, max_PIP = 0.2, nearest_cs_PIP = 0.15,
    max_PIP_SnpEff = "MODERATE",
    stringsAsFactors = FALSE
  )
  cred <- data.frame(
    Chr = "chr1", Pos = 1:3, PIP = c(0.2, 0.1, 0.05),
    in_credible_set = TRUE, stringsAsFactors = FALSE
  )
  p3 <- lazyGas:::.e3_build_payload("G1", "n", "gwas", cand, cred, peak_id = "1")
  expect_false("resolution" %in% names(p3))
  expect_false("resolution_for_e9" %in% names(p3))
  expect_true("max_PIP" %in% names(p3))
  expect_identical(p3$max_PIP_SnpEff, "MODERATE")
  expect_identical(lazyGas:::.e3_prompts(p3)$return_key, "gwas")
  p3q_qual <- lazyGas:::.e3_qualitative_payload(p3)
  expect_identical(p3q_qual$max_PIP_SnpEff, "MODERATE")
  expect_true(p3q_qual$max_PIP %in% c("high", "moderate", "low", "not_available"))

  p3q <- lazyGas:::.e3_build_payload("G1", "n", "qtl", cand, cred, peak_id = "1")
  expect_true("nearest_cs_PIP" %in% names(p3q))
  expect_null(p3q$max_PIP)
  expect_null(p3q$max_PIP_SnpEff)
})

test_that("SnpEff keeps worst ANN per site; no multi-transcript double-count", {
  snp <- data.frame(
    Gene_ID = rep("G1", 6L),
    Chr = rep("chr1", 6L),
    Pos = rep(100L, 6L),
    Allele = rep("A", 6L),
    Annotation_Impact = c("HIGH", "HIGH", "HIGH", "LOW", "MODIFIER", "MODERATE"),
    Annotation = c(
      "frameshift_variant", "frameshift_variant", "frameshift_variant",
      "synonymous_variant", "upstream_gene_variant", "missense_variant"
    ),
    Feature_ID = paste0("TX", 1:6),
    `HGVS.p` = c(
      "p.Arg38fs", "p.Arg38fs", "p.Arg38fs",
      "p.Arg38Arg", "", "p.Arg38His"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  red <- lazyGas:::.snpeff_worst_ann_per_site(snp)
  expect_equal(nrow(red), 1L)
  expect_identical(as.character(red$Annotation_Impact), "HIGH")

  ic <- lazyGas:::.e2_impact_counts(snp)
  expect_equal(unname(ic$counts[["HIGH"]]), 1L)
  expect_equal(unname(ic$counts[["MODERATE"]]), 0L)
  expect_equal(unname(ic$counts[["LOW"]]), 0L)
  expect_equal(unname(ic$counts[["MODIFIER"]]), 0L)
  expect_equal(length(ic$high_effects), 1L)
  expect_match(ic$high_effects[[1L]]$effect, "frameshift")

  snp2 <- rbind(
    snp,
    data.frame(
      Gene_ID = "G1",
      Chr = "chr1",
      Pos = 200L,
      Allele = "T",
      Annotation_Impact = "LOW",
      Annotation = "synonymous_variant",
      Feature_ID = "TX9",
      `HGVS.p` = "p.Leu10Leu",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
  ic2 <- lazyGas:::.e2_impact_counts(snp2)
  expect_equal(unname(ic2$counts[["HIGH"]]), 1L)
  expect_equal(unname(ic2$counts[["LOW"]]), 1L)

  collapsed <- lazyGas:::.collapseSnpEff(transform(snp2, negLog10P = 5))
  expect_equal(as.integer(collapsed$HIGH[1L]), 1L)
  expect_equal(as.integer(collapsed$LOW[1L]), 1L)
  expect_equal(as.integer(collapsed$MODERATE[1L]), 0L)
})

test_that("E5–E7 empty skip; E9/E10 return keys", {
  expect_null(lazyGas:::.e5_build_payload("G1", ann_row = list(), go_cols = "GO"))
  p5 <- lazyGas:::.e5_build_payload(
    "G1", ann_row = list(GO = "GO:0001; starch binding"), go_cols = "GO"
  )
  expect_true(length(p5$terms) >= 1L)
  expect_identical(lazyGas:::.e5_prompts(p5)$return_key, "go")
  expect_identical(lazyGas:::.e6_prompts(list())$return_key, "kegg")
  expect_identical(lazyGas:::.e7_prompts(list())$return_key, "domains")

  q <- list(
    action_phrases = "bind starch",
    noun_phrases = "grain quality",
    words = "starch",
    synonym_phrases = list(list(phrase = "lipid", from_user = "starch")),
    related_phrases = list(list(phrase = "fatty acid", from_user = "starch"))
  )
  hit <- lazyGas:::.e5_build_payload(
    "G1",
    ann_row = list(GO = "starch binding; lipid transport; photosynthesis"),
    go_cols = "GO",
    download = FALSE,
    query = q
  )
  expect_equal(sort(hit$terms), sort(c("starch binding", "lipid transport")))
  expect_false(isTRUE(hit$llm_skip))
  expect_null(hit$go_ids)
  expect_null(hit$ancestor_terms)
  pr <- lazyGas:::.e5_prompts(hit)
  expect_match(pr$system, "matched the phenotype query")
  expect_false(grepl("photosynthesis", pr$user, fixed = TRUE))
  expect_false(grepl("query_matched", pr$user, fixed = TRUE))

  miss <- lazyGas:::.e5_build_payload(
    "G1",
    ann_row = list(GO = "photosynthesis"),
    go_cols = "GO",
    download = FALSE,
    query = q
  )
  expect_true(isTRUE(miss$llm_skip))
  expect_length(miss$terms, 0L)

  kegg <- lazyGas:::.e6_build_payload(
    "G1",
    ann_row = list(
      KEGG = "starch and sucrose metabolism; photosynthesis"
    ),
    kegg_cols = "KEGG",
    download = FALSE,
    query = q
  )
  kept <- vapply(kegg$entries, function(e) e$name, character(1L))
  expect_equal(kept, "starch and sucrose metabolism")
  expect_match(lazyGas:::.e6_prompts(kegg)$system, "matched the phenotype query")

  p10 <- lazyGas:::.e10_build_payload(
    gene_id = "G1",
    name = "n",
    phenotype = "Amylose content",
    prose = list(keywords = "starch"),
    coded = list(HIGH = 0L, dist2peak_bp = 10)
  )
  expect_identical(p10$phenotype, "Amylose content")
  expect_identical(lazyGas:::.e10_prompts(p10)$return_key, "interpretation")
  expect_match(lazyGas:::.e10_prompts(p10)$system, "Plausibility")
  expect_match(
    lazyGas:::.e10_prompts(p10)$system,
    "causal gene for the GWAS peak"
  )
  expect_match(lazyGas:::.e10_prompts(p10)$user, "Amylose content", fixed = TRUE)
  p10$trait_text <- "UNIQUE_QUERY_PHRASE_LIST"
  expect_false(grepl(
    "UNIQUE_QUERY_PHRASE_LIST",
    lazyGas:::.e10_prompts(p10)$user,
    fixed = TRUE
  ))
  p10$hypothesis_views <- list(list(Gene_ID = "OTHER", view = "function"))
  p10$view_conflicts <- list("OTHER versus G1")
  pr10 <- lazyGas:::.e10_prompts(p10)
  expect_match(pr10$system, "this Gene_ID")
  expect_match(pr10$system, "relation direct means one edge")
  expect_match(pr10$system, "relation indirect means two or more edges")
  expect_match(pr10$system, "where the supplied channels agree")
  expect_match(pr10$system, "similar reading of that channel")
  expect_match(pr10$system, "actual effect of the variants is unclear")
  expect_match(pr10$system, "protein's function may be seriously affected")
  p10$coded$domain_overlaps <- list(list(
    name = "DNA-binding domain",
    aa_start = 10,
    aa_end = 40,
    worst_overlapping_impact = "HIGH"
  ))
  pr_dom <- lazyGas:::.e10_prompts(p10)
  expect_match(pr_dom$user, "DNA-binding domain", fixed = TRUE)
  expect_match(pr_dom$user, "HIGH", fixed = TRUE)
  expect_false(grepl("aa_start", pr_dom$user, fixed = TRUE))
  expect_false(grepl("category words only", pr10$user, fixed = TRUE))
  expect_false(grepl("category words only", pr10$system, fixed = TRUE))
  expect_false(grepl("OTHER", pr10$user, fixed = TRUE))
  expect_false(grepl("hypothesis_views", pr10$user, fixed = TRUE))
  p10$literature <- list(list(
    path = "G1-regulate-flowering time",
    n_edges = 1L,
    relation = "direct"
  ))
  pr_lit <- lazyGas:::.e10_prompts(p10)
  expect_match(pr_lit$user, "G1-regulate-flowering time", fixed = TRUE)
  expect_match(pr_lit$user, "direct", fixed = TRUE)

  p9 <- lazyGas:::.e9_build_payload(
    "G1", "n",
    coded = list(HIGH = 0L, max_PIP = 0.01, dist2peak_bp = 10),
    resolution = "low",
    n_cs_variants = 20,
    mapping_mode = "gwas"
  )
  expect_identical(p9$peak$resolution, "low")
  expect_identical(p9$peak$resolution_label, "not resolved")
  expect_identical(lazyGas:::.e9_prompts(p9)$return_key, "validity")
})

test_that("GO and KEGG keep only names matched by the phenotype query", {
  q <- structure(
    list(
      action_phrases = "synthesize starch",
      noun_phrases = "starch biosynthesis",
      words = "starch",
      synonym_phrases = list(list(phrase = "amylose", from_user = "starch")),
      related_phrases = list(list(phrase = "endosperm", from_user = "starch"))
    ),
    class = c("PhenotypeQuery", "list")
  )
  cache <- tempfile("go_cache_")
  dir.create(cache)
  p5 <- lazyGas:::.e5_build_payload(
    "G1",
    ann_row = list(GO = "starch binding; lipid transport; amylose metabolic process"),
    go_cols = "GO",
    cache_dir = cache,
    download = FALSE,
    query = q
  )
  expect_false(isTRUE(p5$llm_skip))
  expect_true(all(c("starch binding", "amylose metabolic process") %in% p5$terms))
  expect_false("lipid transport" %in% p5$terms)
  expect_null(p5$ancestor_terms)
  expect_match(lazyGas:::.e5_prompts(p5)$system, "matched the phenotype query")

  kept <- lazyGas:::.e_restrict_payload_to_query(
    list(
      entries = list(
        list(name = "Starch and sucrose metabolism", kind = "pathway"),
        list(name = "Fatty acid biosynthesis", kind = "pathway")
      )
    ),
    q,
    "entries"
  )
  nms <- vapply(kept$entries, function(e) e$name, character(1L))
  expect_true(any(grepl("Starch", nms)))
  expect_false(any(grepl("Fatty", nms)))

  miss <- lazyGas:::.e5_build_payload(
    "G1",
    ann_row = list(GO = "lipid transport"),
    go_cols = "GO",
    cache_dir = cache,
    download = FALSE,
    query = q
  )
  expect_true(isTRUE(miss$llm_skip))
  unlink(cache, recursive = TRUE)
})

test_that("domains payload is variant overlap, not the annotation-table list", {
  p7 <- lazyGas:::.e7_build_payload(
    "G1", "n",
    domain_overlaps = list(list(
      name = "Glycosyltransferase",
      aa_start = 10,
      aa_end = 40,
      worst_overlapping_impact = "MODERATE"
    ))
  )
  expect_identical(p7$domains[[1L]]$name, "Glycosyltransferase")
  expect_identical(p7$domains[[1L]]$worst_overlapping_impact, "MODERATE")
  expect_null(p7$domains[[1L]]$aa_start)
  expect_match(lazyGas:::.e7_prompts(p7)$system, "variant")
  expect_null(lazyGas:::.e7_build_payload("G1", "n", list()))
  html <- lazyGas:::.report_domain_overlap_html(list(list(
    name = "Glycosyltransferase",
    aa_start = 10,
    aa_end = 40,
    worst_overlapping_impact = "MODERATE"
  )))
  expect_match(html, "Glycosyltransferase")
  expect_match(html, "MODERATE")
})

test_that("Yanai tau and B5 number allowlist", {
  expect_equal(lazyGas:::.yanai_tau(c(10, 0, 0)), 1)
  expect_true(is.na(lazyGas:::.yanai_tau(5)))

  allow <- c(0.2, 10, 3)
  found <- lazyGas:::.e_extract_numbers("PIP 0.2 at 10 bp; n=3")
  expect_true(all(lazyGas:::.e_numbers_allowed(found, allow)))
  found_bad <- lazyGas:::.e_extract_numbers("score 0.99 invented")
  expect_false(all(lazyGas:::.e_numbers_allowed(found_bad, allow)))

  # Label digits from payload remain allowlisted; invented quantities are not.
  allow_lab <- lazyGas:::.e_collect_allowed_numbers(
    list(domains = list(list(name = "Glycosyl transferase family 1", source = "pfam")))
  )
  expect_true(1 %in% allow_lab)
  expect_false(all(lazyGas:::.e_numbers_allowed(c(2.4), allow_lab)))

  rule <- lazyGas:::.e_no_digits_prose_rule()
  expect_match(rule, "quantitative", ignore.case = TRUE)
  expect_match(lazyGas:::.e7_prompts(list(Gene_ID = "G1", domains = list()))$system, "quantitative", ignore.case = TRUE)
  expect_match(lazyGas:::.e5_prompts(list(Gene_ID = "G1", terms = list()))$system, "quantitative", ignore.case = TRUE)
  expect_match(lazyGas:::.e6_prompts(list(Gene_ID = "G1", entries = list()))$system, "quantitative", ignore.case = TRUE)
})

test_that("E4 reads sample-map text at word boundaries", {
  vocab <- lazyGas:::.e4_load_vocab()
  seedling <- paste(
    "above-ground seedling; whole tissue:",
    "shoot system (PO:0009006): days after germination"
  )
  axes <- lazyGas:::.e4_axes_from_text(seedling, vocab)
  expect_identical(axes$tissue, "shoot")
  expect_identical(axes$stage, "seedling")
  expect_false(identical(axes$tissue, "seed"))
  expect_false(identical(axes$tissue, "stem"))
  expect_identical(
    lazyGas:::.e4_axes_from_text("flag leaf blade", vocab)$tissue,
    "leaf"
  )
  expect_identical(
    lazyGas:::.e4_axes_from_text("aleurone layer", vocab)$tissue,
    "other"
  )
  mat_names <- c("s00001", "s00002")
  mapped <- lazyGas:::.e4_labels_from_sample_map(
    data.frame(
      sample = mat_names,
      tissue = c(seedling, "developing endosperm"),
      stringsAsFactors = FALSE
    ),
    vocab,
    samples = mat_names
  )
  expect_identical(mapped$sample, mat_names)
  expect_identical(mapped$tissue, c("shoot", "endosperm"))
  expect_identical(mapped$stage, c("seedling", "not_available"))
})

test_that("E4 keeps an LLM-accepted tissue out of other", {
  vocab <- lazyGas:::.e4_load_vocab()
  text <- paste(
    "aleurone; 4 h ABA:aleurone layer (PO:0005360):",
    "abscisic acid exposure (PECO:0007105):SRX332136:",
    "Os04g0612000:mRNA-Seq (aleurone):Watanabe et al. 2014 Genomics."
  )
  cands <- lazyGas:::.e4_open_candidates(text)
  expect_true("aleurone" %in% cands)
  expect_true("abscisic acid" %in% cands)
  expect_false(any(grepl("os04|srx|po:", cands)))

  llm <- list(model = "mock", base_url = "http://127.0.0.1:9", timeout = 5)
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      '{"labels":[
        {"phrase":"aleurone","axis":"tissue","label":"aleurone"},
        {"phrase":"abscisic acid","axis":"condition","label":"abscisic acid"}
      ]}'
    },
    .package = "lazyGas"
  )
  mapped <- lazyGas:::.e4_labels_from_sample_map(
    data.frame(sample = "s1", tissue = text, stringsAsFactors = FALSE),
    vocab,
    samples = "s1",
    llm = llm
  )
  expect_identical(mapped$tissue, "aleurone")
  expect_identical(mapped$condition, "abscisic acid")
  expect_identical(mapped$stage, "not_available")

  # A coarse-vocabulary hit is left as it is, so the LLM is not asked.
  asked <- FALSE
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      asked <<- TRUE
      '{"labels":[{"phrase":"aleurone","axis":"tissue","label":"aleurone"}]}'
    },
    .package = "lazyGas"
  )
  shoot <- lazyGas:::.e4_labels_from_sample_map(
    data.frame(
      sample = "s1",
      tissue = "shoot system (PO:0009006): aleurone layer",
      stringsAsFactors = FALSE
    ),
    vocab,
    samples = "s1",
    llm = llm
  )
  expect_identical(shoot$tissue, "shoot")
  expect_false(asked)

  # A name that is not in the phrase is ignored.
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      '{"labels":[{"phrase":"aleurone","axis":"tissue","label":"endosperm"}]}'
    },
    .package = "lazyGas"
  )
  invented <- lazyGas:::.e4_labels_from_sample_map(
    data.frame(sample = "s1", tissue = "aleurone layer", stringsAsFactors = FALSE),
    vocab,
    samples = "s1",
    llm = llm
  )
  expect_identical(invented$tissue, "other")
})

test_that("E4 open-label cache skips a second LLM call", {
  vocab <- lazyGas:::.e4_load_vocab()
  cache <- tempfile(fileext = ".json")
  n <- 0L
  llm <- list(model = "mock", base_url = "http://127.0.0.1:9", timeout = 5)
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      n <<- n + 1L
      '{"labels":[{"phrase":"aleurone","axis":"tissue","label":"aleurone"}]}'
    },
    .package = "lazyGas"
  )
  map <- data.frame(
    sample = "s1", tissue = "aleurone layer", stringsAsFactors = FALSE
  )
  once <- function() {
    lazyGas:::.e4_labels_from_sample_map(
      map, vocab, samples = "s1", llm = llm, cache_path = cache
    )
  }
  expect_identical(once()$tissue, "aleurone")
  expect_identical(once()$tissue, "aleurone")
  expect_identical(n, 1L)
})

test_that("E peak reuses a sample map classified before the peak loop", {
  skip_if_not_installed("yaml")
  withr::local_options(list(lazygas.eqg_nli = FALSE))
  prepared <- FALSE
  testthat::local_mocked_bindings(
    .e4_prepare_sample_map = function(...) {
      prepared <<- TRUE
      stop("expression samples were classified again inside a peak", call. = FALSE)
    },
    llmChat = function(messages, ...) {
      user <- paste(vapply(messages, function(m) {
        x <- m$content
        if (is.null(x) || !length(x)) "" else as.character(x)[1L]
      }, character(1L)), collapse = "\n")
      if (grepl("Phrases \\(JSON array\\)", user)) {
        stop("open-label classify ran inside a peak", call. = FALSE)
      }
      txt <- "Involved in flowering time regulation."
      as.character(jsonlite::toJSON(list(
        keywords = txt, snpeff = txt, gwas = txt, summary = txt,
        interpretation = txt, validity = txt, expression = txt,
        go = txt, kegg = txt, claims = list()
      ), auto_unbox = TRUE))
    },
    .package = "lazyGas"
  )
  wd <- tempfile("lazygas_e_expr_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  writeLazyGasExploreConfig(wd, mapping_mode = "gwas", top_n = Inf)
  gr <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(start = c(1000, 1100), end = c(1000, 2000)),
    strand = c("+", "+"),
    type = c("gene", "CDS"),
    ID = c("G1", "cds1"),
    Parent = c("", "G1")
  )
  cand <- data.frame(
    Gene_ID = "G1", Name = "geneA", Chr = "chr1", dist2peak = 5,
    stringsAsFactors = FALSE
  )
  cred <- data.frame(
    Chr = "chr1", Pos = 1500, PIP = 0.5, in_credible_set = TRUE,
    stringsAsFactors = FALSE
  )
  expr <- matrix(
    c(100, 5),
    nrow = 1L,
    dimnames = list("G1", c("s1", "s2"))
  )
  labeled <- data.frame(
    sample = c("s1", "s2"),
    tissue = c("aleurone", "leaf"),
    stage = c("not_available", "not_available"),
    condition = c("not_available", "not_available"),
    stringsAsFactors = FALSE
  )
  raw_map <- data.frame(
    sample = c("s1", "s2"),
    tissue = c("aleurone layer", "flag leaf blade"),
    stringsAsFactors = FALSE
  )
  e_run <- lazyGas:::.report_e_run_peak(
    work_dir = wd,
    mapping_mode = "gwas",
    simple_candidates = cand,
    credible_set = cred,
    gff = gr,
    expr_mat = expr,
    expression_sample_map = raw_map,
    sample_map = labeled,
    llm = list(model = "mock", base_url = "http://127.0.0.1:9"),
    resolution = "low",
    top_n = Inf,
    cfg = list(id_map_download = FALSE)
  )
  expect_false(prepared)
  p4 <- e_run$gene_results[["G1"]]$payloads$e4
  expect_true("aleurone" %in% p4$tissues_by_level)
  expect_identical(p4$tissues_by_level[1L], "aleurone")
})

test_that("E4 names high-expression tissues when specific", {
  mat <- matrix(
    c(100, 90, 5, 4, 3, 2),
    nrow = 1L,
    dimnames = list("G1", c("leaf_a", "leaf_b", "root_a", "root_b", "seed_a", "seed_b"))
  )
  smap <- data.frame(
    sample = colnames(mat),
    tissue = c("leaf", "leaf", "root", "root", "seed", "seed"),
    stringsAsFactors = FALSE
  )
  p4 <- lazyGas:::.e4_build_payload("G1", expr_mat = mat, sample_map = smap)
  expect_true(p4$specificity$tissue_summary %in% c("high", "moderate"))
  expect_true(p4$specificity$summary %in% c("high", "moderate"))
  expect_true("leaf" %in% p4$high_tissues)
  expect_identical(p4$tissues_by_level[1L], "leaf")
  expect_identical(p4$matrix_scale, "abundance")
  expect_true(is.finite(p4$relative_level$cohort_size))
  pr <- lazyGas:::.e4_prompts(p4)
  expect_match(pr$system, "high_expression_tissues")
  tmpl <- lazyGas:::.e_template_text("expression", "G1", p4)
  expect_match(tmpl, "leaf")
})

test_that("E4 row-Z SD heuristic warns softly without hard-stop", {
  set.seed(1L)
  # Near unit row SD → Z-like suspicion
  zmat <- matrix(
    rnorm(5L * 6L),
    nrow = 5L,
    dimnames = list(paste0("G", 1:5), paste0("s", 1:6))
  )
  expect_warning(
    msg <- lazyGas:::.e4_warn_row_z(zmat, emit = TRUE),
    "row-Z|abundance|Median row SD",
    ignore.case = TRUE
  )
  expect_true(is.character(msg) && nzchar(msg))
  expect_match(msg, "hard-stop", fixed = TRUE)

  # Clear abundance scale → no warning message
  amat <- matrix(
    c(100, 90, 5, 4, 3, 2,
      80, 70, 6, 5, 4, 3,
      60, 50, 8, 7, 2, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(c("G1", "G2", "G3"), paste0("s", 1:6))
  )
  expect_null(lazyGas:::.e4_warn_row_z(amat, emit = TRUE))
  # Payload still builds under abundance (soft contract)
  p <- lazyGas:::.e4_build_payload("G1", expr_mat = amat, sample_map = NULL)
  expect_identical(p$matrix_scale, "abundance")
  expect_true(is.finite(p$specificity$combination_tau) ||
                is.finite(p$specificity$tissue_tau))
})

test_that("E4 combo tau drops query-axis not_available; Z nulls tau", {
  mat <- matrix(
    c(100, 90, 5, 4, 50, 40),
    nrow = 1L,
    dimnames = list("G1", paste0("s", 1:6))
  )
  smap <- data.frame(
    sample = colnames(mat),
    tissue = c("leaf", "leaf", "root", "root", "leaf", "leaf"),
    stage = c("veg", "veg", "veg", "veg", "not_available", "not_available"),
    condition = c("control", "control", "control", "control", "drought", "drought"),
    stringsAsFactors = FALSE
  )
  p <- lazyGas:::.e4_build_payload(
    "G1", expr_mat = mat, sample_map = smap,
    cfg = list(query_axes = c("tissue", "stage", "condition"))
  )
  # columns 5–6 dropped from combo because stage is not_available on query axis
  expect_true(is.finite(p$specificity$combination_tau))
  expect_equal(p$n_states_combination, 2L)

  pz <- lazyGas:::.e4_build_payload(
    "G1", expr_mat = mat, sample_map = smap,
    cfg = list(matrix_scale = "row_zscore")
  )
  expect_null(pz$specificity$combination_tau)
  expect_null(pz$specificity$summary)
  expect_null(pz$relative_level$band)
  expect_identical(pz$relative_level$reason, "row_zscore_height_not_applicable")
})

test_that("E4 relative height can restrict to same biotype", {
  mat <- matrix(
    c(
      100, 100,
      10, 10,
      50, 50
    ),
    nrow = 3L, byrow = TRUE,
    dimnames = list(c("G1", "G2", "G3"), c("leaf", "root"))
  )
  bt <- c(G1 = "protein_coding", G2 = "lncRNA", G3 = "protein_coding")
  p <- lazyGas:::.e4_build_payload(
    "G1", expr_mat = mat, sample_map = NULL,
    cfg = list(gene_biotype = bt)
  )
  expect_equal(p$relative_level$cohort_size, 2L)
  expect_match(p$relative_level$basis, "protein_coding")
})

test_that("E3 and E9 prompts carry QTL ABF cues", {
  p3 <- list(mode = "qtl", peak = list(n_cs_variants = 3L), Gene_ID = "G1",
             dist2peak_bp = 10, negLog10P = 5, nearest_cs_PIP = 0.2)
  expect_match(lazyGas:::.e3_prompts(p3)$system, "ABF")
  p9 <- list(
    peak = list(n_cs_variants = 2L, resolution = "low",
                resolution_label = "not resolved"),
    Gene_ID = "G1", mapping_mode = "qtl",
    dist2peak_bp = 1, negLog10P = 2, max_PIP = NULL, nearest_cs_PIP = 0.1,
    worst_impact = "LOW", HIGH = 0L, MODERATE = 0L, LOW = 1L, MODIFIER = 0L,
    domain_overlap_n = 0L
  )
  expect_match(lazyGas:::.e9_prompts(p9)$system, "ABF")
})

test_that("E gene loop with mocked LLM and HTML order", {
  skip_if_not_installed("yaml")
  withr::local_options(list(lazygas.eqg_nli = FALSE))
  testthat::local_mocked_bindings(
    llmHealthCheck = function(...) TRUE,
    llmChat = function(messages, ...) {
      txt <- "Involved in flowering time regulation."
      as.character(jsonlite::toJSON(list(
        keywords = txt, snpeff = txt, gwas = txt, summary = txt,
        interpretation = txt, validity = txt, go = txt, kegg = txt,
        claims = list()
      ), auto_unbox = TRUE))
    },
    .package = "lazyGas"
  )
  wd <- tempfile("lazygas_e_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  writeLazyGasExploreConfig(wd, mapping_mode = "gwas", top_n = Inf)

  gr <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(start = c(1000, 1100), end = c(1000, 2000)),
    strand = c("+", "+"),
    type = c("gene", "CDS"),
    ID = c("G1", "cds1"),
    Parent = c("", "G1")
  )
  cand <- data.frame(
    Gene_ID = "G1", Name = "geneA", Chr = "chr1", dist2peak = 5,
    stringsAsFactors = FALSE
  )
  cred <- data.frame(
    Chr = "chr1", Pos = 1500, PIP = 0.5, in_credible_set = TRUE,
    stringsAsFactors = FALSE
  )
  ann <- data.frame(
    Gene_ID = "G1",
    Description = "Involved in flowering time regulation.",
    GO = "flowering involvement",
    stringsAsFactors = FALSE
  )
  llm <- list(model = "mock", base_url = "http://127.0.0.1:9")
  map <- data.frame(
    column = c("Description", "GO"),
    class = c("free_description", "go"),
    note = c("test", "test"),
    agreement = c(1, 1),
    low_confidence = c(FALSE, FALSE),
    votes = c("free_description:1", "go:1"),
    stringsAsFactors = FALSE
  )
  lazyGas:::.write_ann_column_map(wd, map)

  e_run <- lazyGas:::.report_e_run_peak(
    work_dir = wd,
    mapping_mode = "gwas",
    simple_candidates = cand,
    credible_set = cred,
    gff = gr,
    ann = ann,
    snpeff = NULL,
    llm = llm,
    resolution = "low",
    top_n = Inf,
    cfg = list(id_map_download = FALSE)
  )
  expect_equal(nrow(e_run$genes), 1L)
  gr1 <- e_run$gene_results[["G1"]]
  expect_true(nzchar(gr1$results$keywords$text))
  expect_true(nzchar(gr1$results$interpretation$text))
  expect_true(nzchar(gr1$results$validity$text))
  expect_true(!isTRUE(gr1$results$go$skipped))

  html <- lazyGas:::.report_evidence_html_e(e_run)
  expect_match(html, "GWAS / position")
  expect_match(html, "Variant effect \\(SnpEff\\)")
  expect_match(html, "Keywords / annotation")
  expect_false(grepl("Brief summary", html, fixed = TRUE))
  expect_match(html, "Integrated interpretation")
  expect_match(html, "Brief validity")
  expect_true(regexpr("GO", html) < regexpr("Integrated interpretation", html))
})
