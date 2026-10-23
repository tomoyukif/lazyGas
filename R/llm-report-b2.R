################################################################################
# Phase 2 B2/B4: HTML report helpers (English chrome; ja = translate LLM prose only)

#' Report UI strings (English only; B4)
#'
#' Chrome labels are always English. \code{language} is accepted for API
#' compatibility but ignored.
#'
#' @keywords internal
.report_i18n <- function(language = c("en", "ja")) {
  if (!missing(language)) {
    language <- match.arg(language)
  }
  list(
    basic_info = "Basic information",
    input_files = "Input files",
    samples = "Samples",
    markers = "Markers",
    phenotype = "Phenotype",
    non_missing = "Non-missing phenotype",
    candidate_list = "Candidate list",
    hypothesis_cards = "Hypothesis cards",
    evidence = "Evidence",
    genes_in_region = "Genes in candidate region",
    selected_by = "Selected by",
    selected_composite = "composite_score ranking (Candidate list top N)",
    selected_card = "hypothesis cards (champion / support)",
    selected_both = "both composite_score ranking and hypothesis cards",
    score_note = paste(
      "Scores are a weighted sum of values normalized to 0–1",
      "among candidates within this peak"
    ),
    composite = "composite",
    gwas_pos = "GWAS / position",
    snpeff = "Variant effect (SnpEff)",
    keywords = "Keywords / annotation",
    expression = "Expression",
    go = "GO",
    kegg = "KEGG",
    domains = "Domains",
    interpretation = "Integrated interpretation",
    validity = "Brief validity / caveats",
    literature = "Literature",
    ortholog = "Ortholog",
    credible_set = "Credible set",
    variants = "variants",
    related_peaks = "Related peaks (grouped)",
    resolvable = "resolvable",
    partially_resolvable = "partially resolvable",
    not_resolved = "not resolved",
    verification = "Evidence verification",
    claims_checked = "Claims checked",
    supported = "Supported",
    unsupported = "Unsupported (marked only)",
    congruence = "Congruence rate",
    marked_claims = "Marked unsupported claims"
  )
}

#' @keywords internal
.report_escape_html <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

#' @keywords internal
.report_fmt_score <- function(x) {
  x <- as.numeric(x)
  out <- rep("0.000", length(x))
  ok <- is.finite(x)
  out[ok] <- sprintf("%.3f", x[ok])
  out
}

#' @keywords internal
.report_name_cell <- function(x) {
  x <- as.character(x)
  if (length(x) != 1L) {
    x <- x[1L]
  }
  if (is.na(x) || !nzchar(trimws(x))) {
    return("")
  }
  trimws(x)
}

#' Require credible sets + GFF for report peaks (SnpEff optional)
#' @param gff GRanges gene models (required).
#' @return Invisible list with \code{has_snpeff} logical.
#' @keywords internal
.report_require_cs_gff <- function(object, pheno_name, peak_ids, gff) {
  if (is.null(gff) || !inherits(gff, "GRanges") || !length(gff)) {
    stop(
      "GFF (GRanges) is required for llm_report(). ",
      "Pass gff= from rtracklayer::import.gff() / listCandidate().",
      call. = FALSE
    )
  }
  peak_ids <- unique(as.character(peak_ids))
  peak_ids <- peak_ids[!is.na(peak_ids) & nzchar(peak_ids)]
  for (pid in peak_ids) {
    cred <- tryCatch(
      lazyData(
        object = object,
        dataset = "credible_set",
        pheno = pheno_name,
        kind = paste0("peak_", pid)
      ),
      error = function(e) NULL
    )
    if (is.null(cred) || !nrow(cred) || !"PIP" %in% names(cred)) {
      stop(
        "Credible set required for peak ", pid,
        " (phenotype '", pheno_name, "'). Run calcCredibleSet() first.",
        call. = FALSE
      )
    }
  }
  snpeff <- tryCatch(
    lazyData(object = object, dataset = "snpeff", pheno = pheno_name),
    error = function(e) NULL
  )
  has_snpeff <- !(is.null(snpeff) || !nrow(snpeff) || !"Gene_ID" %in% names(snpeff))
  invisible(list(has_snpeff = has_snpeff))
}

# Backward-compatible alias
#' @rdname dot-report_require_cs_gff
#' @keywords internal
.report_require_snpeff_cs <- function(object, pheno_name, peak_ids, gff = NULL) {
  .report_require_cs_gff(
    object = object,
    pheno_name = pheno_name,
    peak_ids = peak_ids,
    gff = gff
  )
}

#' Ensure finemap is among ranking sources/weights for llm_report
#' @keywords internal
.report_sources_with_finemap <- function(sources, weights) {
  sources <- unique(c(as.character(sources), "finemap"))
  sources <- match.arg(sources, choices = .EVIDENCE_SOURCE_CHOICES, several.ok = TRUE)
  if (is.null(weights) || !length(weights)) {
    weights <- phase1DefaultWeights()
  }
  weights <- unlist(weights)
  if (!"finemap" %in% names(weights)) {
    weights <- c(weights, finemap = 0.5)
  }
  list(sources = sources, weights = weights)
}

#' Credible-set summary line under a peak heading
#' @keywords internal
.report_cs_comment_html <- function(object, pheno_name, peak_id, language = "en") {
  ui <- .report_i18n(language)
  cred <- lazyData(
    object = object,
    dataset = "credible_set",
    pheno = pheno_name,
    kind = paste0("peak_", peak_id)
  )
  n_in <- if ("in_credible_set" %in% names(cred)) {
    sum(as.logical(cred$in_credible_set), na.rm = TRUE)
  } else {
    NA_integer_
  }
  summ <- attr(cred, "summary")
  if (!is.null(summ$n_variants_in_set)) {
    n_in <- as.integer(summ$n_variants_in_set)[1L]
  }
  if (!is.null(summ$n_variants_in_locus)) {
    n_locus <- as.integer(summ$n_variants_in_locus)[1L]
  } else {
    n_locus <- nrow(cred)
  }
  resolution <- if (!is.null(summ$resolution)) {
    as.character(summ$resolution)[1L]
  } else if (is.finite(n_in) && n_in <= 3L) {
    "high"
  } else if (is.finite(n_in) && n_in <= 10L) {
    "moderate"
  } else {
    "low"
  }
  label <- switch(
    resolution,
    high = ui$resolvable,
    moderate = ui$partially_resolvable,
    ui$not_resolved
  )
  detail <- if (!is.null(summ$message) && nzchar(as.character(summ$message)[1L])) {
    paste0(" (", .report_escape_html(summ$message[1L]), ")")
  } else {
    ""
  }
  cs_line <- sprintf(
    "<p><strong>%s:</strong> %s %s — %s%s</p>",
    .report_escape_html(ui$credible_set),
    .report_escape_html(as.character(n_in)),
    .report_escape_html(ui$variants),
    .report_escape_html(label),
    detail
  )
  related_line <- .report_related_peaks_html(
    object = object,
    pheno_name = pheno_name,
    peak_id = peak_id,
    language = language
  )
  paste0(cs_line, related_line)
}

#' Related peaks from recalc/groups (may include other chromosomes).
#' @keywords internal
.report_related_peaks_html <- function(object, pheno_name, peak_id, language = "en") {
  ui <- .report_i18n(language)
  grp <- tryCatch(
    lazyData(object = object, dataset = "groups", pheno = pheno_name),
    error = function(e) NULL
  )
  if (is.null(grp) || !nrow(grp) || !"grouped_with" %in% names(grp)) {
    return("")
  }
  pid <- as.character(peak_id)[1L]
  peak_ids <- as.character(grp$peak_ID)
  gwith <- as.character(grp$grouped_with)
  related <- unique(c(
    peak_ids[!is.na(gwith) & gwith == pid],
    gwith[!is.na(peak_ids) & peak_ids == pid]
  ))
  related <- related[
    !is.na(related) & nzchar(related) & related != pid
  ]
  if (!length(related)) {
    return("")
  }
  sprintf(
    "<p><strong>%s:</strong> %s</p>\n",
    .report_escape_html(ui$related_peaks),
    .report_escape_html(paste(related, collapse = ", "))
  )
}

#' HTML id for an Evidence gene heading
#' @keywords internal
.report_evidence_anchor_id <- function(gene_id, peak_id = NULL) {
  gid <- as.character(gene_id)[1L]
  if (!nzchar(gid) || is.na(gid)) {
    return("evidence-gene-unknown")
  }
  gene <- gsub("[^A-Za-z0-9_-]", "_", gid)
  pk <- as.character(peak_id %||% "")[1L]
  if (!nzchar(pk) || is.na(pk)) {
    return(paste0("evidence-gene-", gene))
  }
  pk <- gsub("[^A-Za-z0-9_-]", "_", pk)
  paste0("evidence-gene-p", pk, "-", gene)
}

#' Gene_ID cell: link to Evidence heading when that gene has Evidence
#' @keywords internal
.report_link_gene_id_html <- function(gene_id,
                                        evidence_gene_ids = NULL,
                                        peak_id = NULL) {
  gid <- as.character(gene_id)[1L]
  if (!nzchar(gid) || is.na(gid)) {
    return(.report_escape_html("(none)"))
  }
  esc <- .report_escape_html(gid)
  ev <- unique(stats::na.omit(as.character(evidence_gene_ids %||% character())))
  if (length(ev) && gid %in% ev) {
    return(sprintf(
      "<a href=\"#%s\">%s</a>",
      .report_escape_html(.report_evidence_anchor_id(gid, peak_id)),
      esc
    ))
  }
  esc
}

#' Normalize chromosome labels for overlap checks (chr06 / 06 / 6 → 6)
#' @keywords internal
.report_norm_chr <- function(x) {
  x <- tolower(as.character(x))
  x <- sub("^chr", "", x)
  num <- grepl("^[0-9]+$", x)
  stripped <- sub("^0+", "", x)
  stripped[!nzchar(stripped) & num] <- "0"
  x[num] <- stripped[num]
  x
}

#' Count genes overlapping the peak candidate region (CS∩GFF)
#'
#' Prefers \code{gff_windows} (same windows as the E path). Falls back to
#' \code{rank_peak} intervals when \code{Gene_end} is present. Never treats
#' \code{Gene_start} alone as a zero-width gene (that falsely yielded 0).
#'
#' @keywords internal
.report_n_genes_in_region <- function(rank_peak,
                                      chr,
                                      region_start,
                                      region_end,
                                      gff_windows = NULL) {
  rs <- suppressWarnings(as.numeric(region_start)[1L])
  re <- suppressWarnings(as.numeric(region_end)[1L])
  chr_s <- as.character(chr)[1L]
  region_ok <- is.finite(rs) && is.finite(re) && nzchar(chr_s) && !is.na(chr_s)

  if (region_ok && !is.null(gff_windows) && is.data.frame(gff_windows) &&
      nrow(gff_windows) &&
      all(c("Gene_ID", "Chr", "window_start", "window_end") %in% names(gff_windows))) {
    gchr <- .report_norm_chr(gff_windows$Chr)
    gst <- suppressWarnings(as.numeric(gff_windows$window_start))
    gend <- suppressWarnings(as.numeric(gff_windows$window_end))
    ids <- as.character(gff_windows$Gene_ID)
    overlaps <- gchr == .report_norm_chr(chr_s) &
      is.finite(gst) & is.finite(gend) &
      gst <= re & gend >= rs
    return(length(unique(ids[overlaps & !is.na(ids) & nzchar(ids)])))
  }

  if (is.null(rank_peak) || !nrow(rank_peak) || !"Gene_ID" %in% names(rank_peak)) {
    return(0L)
  }
  ids <- as.character(rank_peak$Gene_ID)
  has_end <- "Gene_end" %in% names(rank_peak) &&
    any(is.finite(suppressWarnings(as.numeric(rank_peak$Gene_end))))
  has_coords <- region_ok &&
    all(c("Gene_chr", "Gene_start") %in% names(rank_peak)) &&
    has_end
  if (!has_coords) {
    # Missing Gene_end: do not pretend Gene_start is a point gene.
    return(length(unique(ids[!is.na(ids) & nzchar(ids)])))
  }
  gchr <- .report_norm_chr(rank_peak$Gene_chr)
  gst <- suppressWarnings(as.numeric(rank_peak$Gene_start))
  gend <- suppressWarnings(as.numeric(rank_peak$Gene_end))
  same_chr <- gchr == .report_norm_chr(chr_s)
  overlaps <- same_chr & is.finite(gst) & is.finite(gend) &
    gst <= re & gend >= rs
  length(unique(ids[overlaps & !is.na(ids) & nzchar(ids)]))
}

.report_candidate_table_html <- function(rank_sub,
                                         sources,
                                         language = "en",
                                         evidence_gene_ids = NULL,
                                         peak_id = NULL) {
  ui <- .report_i18n(language)
  sources <- intersect(as.character(sources), .EVIDENCE_SOURCE_CHOICES)
  if (!length(sources)) {
    sources <- c(
      "annotation", "snpeff", "gwas_dist", "gwas_peak", "expression", "finemap"
    )
  }
  score_cols <- paste0("score_", sources)
  missing <- setdiff(score_cols, names(rank_sub))
  for (mc in missing) {
    rank_sub[[mc]] <- 0
  }
  if (!"composite_score" %in% names(rank_sub)) {
    rank_sub$composite_score <- 0
  }
  if (!"Name" %in% names(rank_sub)) {
    rank_sub$Name <- ""
  }

  header <- c("Gene_ID", "Name", sources, ui$composite)
  th <- paste0(
    "<th>", vapply(header, .report_escape_html, character(1L)), "</th>",
    collapse = ""
  )
  body_rows <- character(nrow(rank_sub))
  for (i in seq_len(nrow(rank_sub))) {
    cells <- c(
      .report_link_gene_id_html(rank_sub$Gene_ID[i], evidence_gene_ids, peak_id),
      .report_escape_html(.report_name_cell(rank_sub$Name[i])),
      .report_fmt_score(unlist(rank_sub[i, score_cols, drop = TRUE])),
      .report_fmt_score(rank_sub$composite_score[i])
    )
    body_rows[i] <- paste0(
      "<tr>",
      paste0("<td>", cells, "</td>", collapse = ""),
      "</tr>"
    )
  }
  paste0(
    "<div class=\"candidate-table-scroll\" style=\"overflow-x: auto;\">\n",
    "<table border=\"1\" cellpadding=\"4\" cellspacing=\"0\">\n",
    "<thead><tr>", th, "</tr></thead>\n",
    "<tbody>\n", paste(body_rows, collapse = "\n"), "\n</tbody>\n",
    "</table>\n</div>\n",
    "<p>", .report_escape_html(ui$score_note), "</p>\n"
  )
}

#' Literature / ortholog path lines for one rank row
#' @keywords internal
.report_network_path_html <- function(row) {
  ev <- .report_row_evidence(row)
  ui <- .report_i18n()
  blocks <- character()
  for (src in c("literature", "ortholog")) {
    paths <- as.character(unlist(ev[[src]]$snippets %||% character(), use.names = FALSE))
    paths <- unique(paths[!is.na(paths) & nzchar(paths)])
    if (!length(paths)) {
      next
    }
    lab <- if (identical(src, "literature")) ui$literature else ui$ortholog
    blocks <- c(
      blocks,
      paste0(
        "<h5>", .report_escape_html(lab), "</h5>\n<ul>\n",
        paste0("<li>", .report_escape_html(paths), "</li>\n", collapse = ""),
        "</ul>\n"
      )
    )
  }
  paste(blocks, collapse = "")
}

#' Parse evidence list from a rank row
#' @keywords internal
.report_row_evidence <- function(row) {
  if (!"evidence_json" %in% names(row) || is.na(row$evidence_json[1L]) ||
      !nzchar(as.character(row$evidence_json[1L]))) {
    return(list())
  }
  tryCatch(
    jsonlite::fromJSON(as.character(row$evidence_json[1L]), simplifyVector = FALSE),
    error = function(e) list()
  )
}

#' Code-written fact blocks for one gene
#' @keywords internal
.report_gene_fact_blocks <- function(row, language = "en") {
  ui <- .report_i18n(language)
  ev <- .report_row_evidence(row)
  gwas <- ev$gwas$details %||% list()
  snpeff <- ev$snpeff$details %||% list()
  fm <- ev$finemap$details %||% list()

  dist <- if (!is.null(gwas$dist2peak)) {
    gwas$dist2peak
  } else if ("dist2peak" %in% names(row)) {
    row$dist2peak[1L]
  } else {
    NA_real_
  }
  nlp <- if (!is.null(gwas$negLog10P)) {
    gwas$negLog10P
  } else if ("negLog10P" %in% names(row)) {
    row$negLog10P[1L]
  } else {
    NA_real_
  }
  pip <- fm$max_PIP %||% NA_real_

  gwas_lines <- c(
    if (is.finite(as.numeric(dist)[1L])) {
      sprintf("dist2peak = %s bp", format(as.numeric(dist)[1L], big.mark = ",", scientific = FALSE))
    },
    if (is.finite(as.numeric(nlp)[1L])) {
      sprintf("negLog10P = %.2f", as.numeric(nlp)[1L])
    },
    if (is.finite(as.numeric(pip)[1L])) {
      sprintf("max_PIP (95%% CS ∩ SnpEff) = %.3f", as.numeric(pip)[1L])
    }
  )
  if (!length(gwas_lines)) {
    gwas_lines <- "No GWAS / position metrics available."
  }

  snp_lines <- character()
  for (nm in c("HIGH", "MODERATE", "LOW", "MODIFIER")) {
    if (!is.null(snpeff[[nm]])) {
      snp_lines <- c(snp_lines, sprintf("%s = %s", nm, snpeff[[nm]]))
    }
  }
  if (!is.null(snpeff$worst_impact)) {
    snp_lines <- c(sprintf("worst_impact = %s", snpeff$worst_impact), snp_lines)
  }
  if (!length(snp_lines)) {
    snp_lines <- "No SnpEff impact counts available."
  }

  has_expr <- !is.null(ev$expression) &&
    (isTRUE(as.numeric(ev$expression$score %||% 0) > 0) ||
       length(ev$expression$snippets %||% NULL) > 0L)

  list(
    gwas_html = paste0(
      "<h5>", .report_escape_html(ui$gwas_pos), "</h5>\n",
      "<ul>",
      paste0("<li>", .report_escape_html(gwas_lines), "</li>", collapse = ""),
      "</ul>\n"
    ),
    snpeff_html = paste0(
      "<h5>", .report_escape_html(ui$snpeff), "</h5>\n",
      "<ul>",
      paste0("<li>", .report_escape_html(snp_lines), "</li>", collapse = ""),
      "</ul>\n"
    ),
    has_expression = has_expr,
    ann_matched = as.character(unlist(
      ev$annotation$details$matched_keywords %||% list(),
      use.names = FALSE
    )),
    ann_matched_synonym = ev$annotation$details$matched_synonym %||% list(),
    ann_matched_related = ev$annotation$details$matched_related %||% list(),
    ann_unmatched = as.character(unlist(
      ev$annotation$details$unmatched_keywords %||% list(),
      use.names = FALSE
    )),
    ann_matched_context = as.character(unlist(
      ev$annotation$details$matched_context %||% list(),
      use.names = FALSE
    )),
    expr_snippets = as.character(unlist(ev$expression$snippets %||% list()))
  )
}

#' Format linked phrase records as "phrase (from user: X)"
#' @keywords internal
.report_format_linked_phrases <- function(items) {
  if (is.null(items) || !length(items)) {
    return(character())
  }
  if (is.data.frame(items)) {
    items <- lapply(seq_len(nrow(items)), function(i) as.list(items[i, , drop = FALSE]))
  }
  vapply(items, function(it) {
    if (is.character(it) && length(it) == 1L) {
      return(as.character(it))
    }
    ph <- as.character(it$phrase %||% "")[1L]
    fu <- as.character(it$from_user %||% "")[1L]
    if (!nzchar(ph)) {
      return("")
    }
    if (nzchar(fu) && !is.na(fu)) {
      sprintf("%s (from user: %s)", ph, fu)
    } else {
      ph
    }
  }, character(1L))
}

#' LLM-free English prose for keyword / expression / validity (A4)
#' @keywords internal
.report_gene_template_prose <- function(facts) {
  matched <- as.character(facts$ann_matched %||% character())
  matched <- matched[!is.na(matched) & nzchar(matched)]
  syn <- .report_format_linked_phrases(facts$ann_matched_synonym %||% list())
  syn <- syn[nzchar(syn)]
  rel <- .report_format_linked_phrases(facts$ann_matched_related %||% list())
  rel <- rel[nzchar(rel)]
  unmatched <- as.character(facts$ann_unmatched %||% character())
  unmatched <- unmatched[!is.na(unmatched) & nzchar(unmatched)]
  ctx <- as.character(facts$ann_matched_context %||% character())
  ctx <- ctx[!is.na(ctx) & nzchar(ctx)]

  parts <- character()
  if (length(matched)) {
    parts <- c(parts, paste0("Matched keywords: ", paste(matched, collapse = ", "), "."))
  }
  if (length(syn)) {
    parts <- c(parts, paste0("Matched synonyms: ", paste(syn, collapse = "; "), "."))
  }
  if (length(rel)) {
    parts <- c(
      parts,
      paste0(
        "Matched related (indirect lexical links): ",
        paste(rel, collapse = "; "),
        "."
      )
    )
  }
  if (length(ctx)) {
    parts <- c(parts, paste0("Matched context: ", paste(ctx, collapse = ", "), "."))
  }
  if (length(unmatched)) {
    parts <- c(
      parts,
      paste0(
        "Unmatched user keywords (no self/synonym/related hit): ",
        paste(unmatched, collapse = ", "),
        "."
      )
    )
  }
  kw <- if (!length(parts)) {
    "No matched phenotype keywords."
  } else {
    paste(parts, collapse = " ")
  }
  expr <- if (isTRUE(facts$has_expression)) {
    if (length(facts$expr_snippets)) {
      paste(facts$expr_snippets, collapse = "; ")
    } else {
      "Expression evidence is present."
    }
  } else {
    NULL
  }
  list(
    keywords = kw,
    expression = expr,
    validity = "Automated template narrative; review the coded metrics above."
  )
}

#' Build LLM evidence payload (keep family-level unmatched; drop scores)
#' @keywords internal
.report_llm_evidence_payload <- function(rank_sub) {
  lapply(seq_len(nrow(rank_sub)), function(i) {
    row <- rank_sub[i, , drop = FALSE]
    ev <- .report_row_evidence(row)
    # Drop ranking scores from annotation details; keep A4 keyword fields
    if (!is.null(ev$annotation$details)) {
      ev$annotation$details$keyword_score <- NULL
      ev$annotation$details$llm_relevance_score <- NULL
    }
    if (!is.null(ev$annotation$score)) {
      ev$annotation$score <- NULL
    }
    list(
      Gene_ID = as.character(row$Gene_ID[1L]),
      Name = .report_name_cell(row$Name[1L]),
      dist2peak = if ("dist2peak" %in% names(row)) row$dist2peak[1L] else NA_real_,
      negLog10P = if ("negLog10P" %in% names(row)) row$negLog10P[1L] else NA_real_,
      evidence = ev
    )
  })
}

#' Ask LLM for English keyword / expression / validity JSON per gene
#' @keywords internal
.report_llm_evidence_prose <- function(rank_sub, query, llm) {
  payload <- .report_llm_evidence_payload(rank_sub)
  system_msg <- paste(
    "You are a plant genetics assistant.",
    "Return ONLY a JSON object keyed by Gene_ID.",
    "Each value must be an object with keys: keywords, expression, validity.",
    "Write all text in English.",
    "Do not invent genes. Do not print composite_score, score_*, keyword_score,",
    "or llm_relevance_score values. Do not mention hit rates or high/low match.",
    "Do not claim a 'semantic match' or embedding similarity.",
    "For keywords: use annotation.details.matched_keywords,",
    "matched_synonym, matched_related, unmatched_keywords, and matched_context.",
    "When citing synonyms or related phrases, include their from_user link.",
    "Describe related hits as indirect lexical links, not direct phenotype proof.",
    "Treat unmatched_keywords (user phrases with no self/synonym/related hit)",
    "as material that may argue against phenotype relevance.",
    "Do not list missed synonym/related strings themselves.",
    "Do not mention tissues/stage/conditions unless they appear in matched_context.",
    "If nothing matched, say briefly that keywords did not match.",
    "For expression: summarize expression snippets if present, else use empty string.",
    "For validity: discuss only SnpEff / GWAS contradictions or missing coded",
    "metrics (distance, PIP, impact). Do not repeat keyword match/unmatch here.",
    "Preserve gene IDs and numeric facts exactly when you mention them."
  )
  user_msg <- jsonlite::toJSON(
    list(phenotype_query = unclass(query), genes = payload),
    auto_unbox = TRUE,
    pretty = TRUE,
    null = "null"
  )
  raw <- llmChat(
    messages = list(
      list(role = "system", content = system_msg),
      list(role = "user", content = user_msg)
    ),
    model = llm$model,
    base_url = llm$base_url,
    json_mode = TRUE,
    timeout = llm$timeout
  )
  parsed <- tryCatch(
    jsonlite::fromJSON(raw, simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (is.null(parsed) || !is.list(parsed)) {
    raw2 <- .llm_scrutiny_pass(
      llm = llm,
      rules = system_msg,
      prior_output = raw,
      problems = "JSON parse failed or not an object keyed by Gene_ID",
      extra_user = user_msg,
      timeout = llm$timeout
    )
    if (!inherits(raw2, "error")) {
      parsed <- tryCatch(
        jsonlite::fromJSON(raw2, simplifyVector = FALSE),
        error = function(e) NULL
      )
    }
  }
  if (is.null(parsed) || !is.list(parsed)) {
    warning("LLM evidence JSON parse failed; using templates.", call. = FALSE)
    return(NULL)
  }
  parsed
}

#' System prompt for Japanese translation of LLM evidence prose (B4)
#' @keywords internal
.report_translate_prose_ja_system <- function() {
  paste(
    "Translate the JSON string values from English to Japanese.",
    "Return ONLY JSON with the same keys and structure",
    "(Gene_ID -> keywords / expression / validity).",
    "Translate natural-language prose values only.",
    "Do not change gene IDs, numbers, units, PIP, -log10P, distances,",
    "or SnpEff impact labels (HIGH, MODERATE, LOW, MODIFIER).",
    "Keep annotation text and matched keyword tokens exactly as in the input.",
    "Keep scientific / technical terms in English",
    "(gene function names, pathways, developmental stages, etc.).",
    "Do not invent genes or claims."
  )
}

#' Translate English prose blocks to Japanese without changing IDs/numbers
#'
#' One scrutiny pass if the first translation is incomplete; then all-or-nothing
#' fallback to English.
#'
#' @keywords internal
.report_translate_prose_ja <- function(prose_by_gene, llm) {
  system_msg <- .report_translate_prose_ja_system()
  user_payload <- jsonlite::toJSON(prose_by_gene, auto_unbox = TRUE, pretty = TRUE)
  raw <- tryCatch(
    llmChat(
      messages = list(
        list(role = "system", content = system_msg),
        list(role = "user", content = user_payload)
      ),
      model = llm$model,
      base_url = llm$base_url,
      json_mode = TRUE,
      timeout = llm$timeout
    ),
    error = function(e) {
      warning(
        "Japanese translation failed; keeping English prose. ",
        conditionMessage(e),
        call. = FALSE
      )
      NULL
    }
  )
  if (is.null(raw) || !nzchar(as.character(raw)[1L])) {
    if (!is.null(raw)) {
      warning("Japanese translation returned empty; keeping English prose.",
              call. = FALSE)
    }
    return(prose_by_gene)
  }
  check_ja <- function(parsed) {
    if (is.null(parsed) || !is.list(parsed)) {
      return(list(ok = FALSE, problems = "JSON parse failed"))
    }
    problems <- character()
    for (gid in names(prose_by_gene)) {
      if (is.null(parsed[[gid]]) || !is.list(parsed[[gid]])) {
        problems <- c(problems, paste0("missing gene object for ", gid))
        next
      }
      src <- prose_by_gene[[gid]]
      for (key in c("keywords", "validity")) {
        if (!is.null(src[[key]]) && nzchar(as.character(src[[key]])[1L]) &&
            (is.null(parsed[[gid]][[key]]) ||
             !nzchar(as.character(parsed[[gid]][[key]])[1L]))) {
          problems <- c(problems, paste0("missing '", key, "' for ", gid))
        }
      }
      if (!is.null(src$expression) && nzchar(as.character(src$expression)[1L]) &&
          (is.null(parsed[[gid]]$expression) ||
           !nzchar(as.character(parsed[[gid]]$expression)[1L]))) {
        problems <- c(problems, paste0("missing 'expression' for ", gid))
      }
    }
    list(ok = !length(problems), problems = problems, parsed = parsed)
  }
  parsed <- tryCatch(
    jsonlite::fromJSON(raw, simplifyVector = FALSE),
    error = function(e) NULL
  )
  chk <- check_ja(parsed)
  if (!isTRUE(chk$ok)) {
    raw2 <- .llm_scrutiny_pass(
      llm = llm,
      rules = system_msg,
      prior_output = raw,
      problems = chk$problems,
      extra_user = user_payload,
      timeout = llm$timeout
    )
    if (!inherits(raw2, "error")) {
      parsed2 <- tryCatch(
        jsonlite::fromJSON(raw2, simplifyVector = FALSE),
        error = function(e) NULL
      )
      chk <- check_ja(parsed2)
    }
  }
  if (!isTRUE(chk$ok)) {
    warning(
      "Japanese translation incomplete; keeping English prose. ",
      paste(chk$problems, collapse = "; "),
      call. = FALSE
    )
    return(prose_by_gene)
  }
  chk$parsed
}

#' Evidence HTML for genes in one peak
#' @keywords internal
.report_evidence_selection_note_html <- function(gene_id,
                                                 selection_map = NULL,
                                                 language = "en") {
  ui <- .report_i18n(language)
  if (is.null(selection_map) || !length(selection_map)) {
    return("")
  }
  gid <- as.character(gene_id)[1L]
  key <- unname(selection_map[gid])
  if (is.null(key) || !length(key) || is.na(key) || !nzchar(as.character(key)[1L])) {
    return("")
  }
  detail <- switch(
    as.character(key)[1L],
    both = ui$selected_both,
    composite = ui$selected_composite,
    card = ui$selected_card,
    NULL
  )
  if (is.null(detail)) {
    return("")
  }
  paste0(
    "<p><em>",
    .report_escape_html(ui$selected_by),
    ": ",
    .report_escape_html(detail),
    "</em></p>\n"
  )
}

#' Evidence HTML for genes in one peak
#' @keywords internal
.report_evidence_html <- function(rank_sub,
                                  query,
                                  language = "en",
                                  llm = NULL,
                                  selection_map = NULL,
                                  peak_id = NULL) {
  ui <- .report_i18n(language)
  if (!nrow(rank_sub)) {
    return(paste0("<p>", .report_escape_html("(no genes)"), "</p>\n"))
  }
  llm <- .require_local_llm(llm = llm)

  prose_map <- .report_llm_evidence_prose(rank_sub, query = query, llm = llm)
  if (is.null(prose_map)) {
    prose_map <- list()
  }

  # Fill missing fields with coded templates (English)
  for (i in seq_len(nrow(rank_sub))) {
    gid <- as.character(rank_sub$Gene_ID[i])
    facts <- .report_gene_fact_blocks(rank_sub[i, , drop = FALSE], language = "en")
    if (is.null(prose_map[[gid]])) {
      prose_map[[gid]] <- .report_gene_template_prose(facts)
    } else {
      tmpl <- .report_gene_template_prose(facts)
      if (is.null(prose_map[[gid]]$keywords) || !nzchar(prose_map[[gid]]$keywords)) {
        prose_map[[gid]]$keywords <- tmpl$keywords
      }
      if (!isTRUE(facts$has_expression)) {
        prose_map[[gid]]$expression <- NULL
      } else if (is.null(prose_map[[gid]]$expression) ||
                 !nzchar(as.character(prose_map[[gid]]$expression))) {
        prose_map[[gid]]$expression <- tmpl$expression
      }
      if (is.null(prose_map[[gid]]$validity) || !nzchar(prose_map[[gid]]$validity)) {
        prose_map[[gid]]$validity <- tmpl$validity
      }
    }
  }

  if (identical(language, "ja")) {
    prose_map <- .report_translate_prose_ja(prose_map, llm = llm)
  }

  parts <- character()
  for (i in seq_len(nrow(rank_sub))) {
    row <- rank_sub[i, , drop = FALSE]
    gid <- as.character(row$Gene_ID[1L])
    nm <- .report_name_cell(row$Name[1L])
    title <- if (nzchar(nm)) {
      paste0(gid, " (", nm, ")")
    } else {
      gid
    }
    facts <- .report_gene_fact_blocks(row, language = language)
    prose <- prose_map[[gid]] %||% .report_gene_template_prose(facts)
    blocks <- c(
      facts$gwas_html,
      facts$snpeff_html,
      .report_network_path_html(row),
      paste0(
        "<h5>", .report_escape_html(ui$keywords), "</h5>\n",
        "<p>", .report_escape_html(prose$keywords %||% ""), "</p>\n"
      )
    )
    if (isTRUE(facts$has_expression) ||
        (is.character(prose$expression) && nzchar(prose$expression))) {
      blocks <- c(
        blocks,
        paste0(
          "<h5>", .report_escape_html(ui$expression), "</h5>\n",
          "<p>", .report_escape_html(prose$expression %||% ""), "</p>\n"
        )
      )
    }
    blocks <- c(
      blocks,
      paste0(
        "<h5>", .report_escape_html(ui$validity), "</h5>\n",
        "<p>", .report_escape_html(prose$validity %||% ""), "</p>\n"
      )
    )
    parts <- c(
      parts,
      paste0(
        "<h4 id=\"", .report_escape_html(.report_evidence_anchor_id(gid, peak_id)), "\">",
        .report_escape_html(title), "</h4>\n",
        .report_evidence_selection_note_html(
          gid,
          selection_map = selection_map,
          language = language
        ),
        paste(blocks, collapse = "")
      )
    )
  }
  paste(parts, collapse = "\n")
}

#' Basic information as HTML
#' @keywords internal
.report_basic_info_html <- function(object, pheno_name, language = "en") {
  ui <- .report_i18n(language)
  gds <- .store_gds_fn(object)
  companion <- .store_path(object)
  if (is.null(companion) || !nzchar(as.character(companion)[1L])) {
    companion <- "(none)"
  } else {
    companion <- normalizePath(as.character(companion)[1L], winslash = "/",
                               mustWork = FALSE)
  }
  n_sam <- as.integer(nsam(object))[1L]
  n_mar <- as.integer(nmar(object))[1L]
  pheno_df <- getPheno(object)$pheno
  pheno_vec <- if (!is.null(pheno_df) && pheno_name %in% names(pheno_df)) {
    pheno_df[[pheno_name]]
  } else {
    rep(NA, n_sam)
  }
  n_obs <- sum(!is.na(pheno_vec))
  pct <- if (is.finite(n_sam) && n_sam > 0L) 100 * n_obs / n_sam else NA_real_
  paste0(
    "<h2>", .report_escape_html(ui$basic_info), "</h2>\n",
    "<ul>\n",
    "<li>", .report_escape_html(ui$input_files), ":\n",
    "<ul>\n",
    "<li>GDS: <code>", .report_escape_html(gds), "</code></li>\n",
    "<li>companion: <code>", .report_escape_html(companion), "</code></li>\n",
    "</ul></li>\n",
    "<li>", .report_escape_html(ui$samples), ": ", n_sam, "</li>\n",
    "<li>", .report_escape_html(ui$markers), ": ", n_mar, "</li>\n",
    "<li>", .report_escape_html(ui$phenotype), ": ",
    .report_escape_html(pheno_name), "</li>\n",
    "<li>", .report_escape_html(ui$non_missing), ": ",
    n_obs, " / ", n_sam,
    if (is.finite(pct)) sprintf(" (%.1f%%)", pct) else "",
    "</li>\n",
    "</ul>\n"
  )
}

#' One peak section HTML
#' @keywords internal
.report_peak_section_html <- function(object,
                                      pheno_name,
                                      peak_id,
                                      chr,
                                      pos,
                                      region_start,
                                      region_end,
                                      rank_peak,
                                      sources,
                                      query,
                                      top_n,
                                      language = "en",
                                      llm = NULL,
                                      e_run = NULL,
                                      reinterpret_peak = NULL,
                                      evidence_rank = NULL,
                                      selection_map = NULL,
                                      gff_windows = NULL) {
  ui <- .report_i18n(language)
  header <- sprintf(
    "Peak %s — %s:%s (%s-%s)",
    as.character(peak_id)[1L],
    as.character(chr)[1L],
    .report_fmt_pos(pos),
    .report_fmt_pos(region_start),
    .report_fmt_pos(region_end)
  )
  n_region <- .report_n_genes_in_region(
    rank_peak = rank_peak,
    chr = chr,
    region_start = region_start,
    region_end = region_end,
    gff_windows = gff_windows
  )
  region_count_html <- paste0(
    "<p>", .report_escape_html(ui$genes_in_region), ": ",
    .report_escape_html(as.character(n_region)), "</p>\n"
  )
  cs_html <- .report_cs_comment_html(
    object = object,
    pheno_name = pheno_name,
    peak_id = peak_id,
    language = language
  )
  sub <- rank_peak
  if (!is.null(sub) && nrow(sub) > 0L) {
    top_n <- as.integer(top_n)[1L]
    if (is.finite(top_n) && top_n > 0L && nrow(sub) > top_n) {
      sub <- sub[seq_len(top_n), , drop = FALSE]
    }
  } else {
    sub <- data.frame()
  }
  evidence_src <- if (!is.null(evidence_rank) && nrow(evidence_rank)) {
    evidence_rank
  } else {
    sub
  }
  evidence_gene_ids <- if (!is.null(e_run) && !is.null(e_run$genes) &&
                           nrow(e_run$genes) && "Gene_ID" %in% names(e_run$genes)) {
    as.character(e_run$genes$Gene_ID)
  } else if (!is.null(evidence_src) && nrow(evidence_src) &&
             "Gene_ID" %in% names(evidence_src)) {
    as.character(evidence_src$Gene_ID)
  } else {
    character()
  }
  if (!is.null(e_run) && length(selection_map) &&
      (is.null(e_run$selection) || !length(e_run$selection))) {
    e_run$selection <- selection_map
  }
  evidence_html <- if (!is.null(e_run)) {
    .report_evidence_html_e(
      e_run,
      language = language,
      peak_id = peak_id,
      rank_sub = evidence_src
    )
  } else {
    .report_evidence_html(
      rank_sub = evidence_src,
      query = query,
      language = language,
      llm = llm,
      selection_map = selection_map,
      peak_id = peak_id
    )
  }
  hyp_html <- ""
  if (!is.null(reinterpret_peak)) {
    hyp_html <- paste0(
      "<h3>", .report_escape_html(ui$hypothesis_cards), "</h3>\n",
      formatPeakReinterpretation(
        reinterpret_peak,
        peak_id = peak_id,
        language = language,
        format = "html",
        evidence_gene_ids = evidence_gene_ids
      )
    )
  }
  # claim_table stays on e_run for per-gene interpretation. It is not
  # rendered, and it is not a debate input.
  debate_html <- ""
  # Same rows as the Candidate list (composite top_n), not the full ranking
  # and not the larger Evidence gene set. Each row is paired with that gene's
  # Integrated interpretation when the E path produced one.
  if (!is.null(sub) && nrow(sub) >= 1L) {
    interps <- NULL
    if (!is.null(e_run) && length(e_run$gene_results)) {
      interps <- vapply(e_run$gene_results, function(gr) {
        txt <- gr$results$interpretation$text
        if (is.null(txt) || !length(txt)) {
          ""
        } else {
          as.character(txt)[1L]
        }
      }, character(1L))
    }
    deb <- buildPeakDebateV1(
      rank_peak = sub,
      interpretations = interps
    )
    deb <- runPeakDebateV1(deb, llm = llm)
    debate_html <- formatPeakDebateHtml(deb)
    if (!is.null(e_run)) {
      e_run$debate <- deb
    }
  }
  paste0(
    "<h2>", .report_escape_html(header), "</h2>\n",
    region_count_html,
    cs_html,
    hyp_html,
    debate_html,
    "<h3>", .report_escape_html(ui$candidate_list), "</h3>\n",
    if (nrow(sub)) {
      .report_candidate_table_html(
        sub,
        sources = sources,
        language = language,
        evidence_gene_ids = evidence_gene_ids,
        peak_id = peak_id
      )
    } else {
      "<p>(no candidates)</p>\n"
    },
    "<h3>", .report_escape_html(ui$evidence), "</h3>\n",
    evidence_html
  )
}

#' Verification section as HTML (B5 deferred; not used by llm_report)
#' @keywords internal
.report_verification_html <- function(verification, language = "en") {
  ui <- .report_i18n(language)
  rate <- verification$congruence_rate
  rate_txt <- if (is.finite(rate)) sprintf("%.1f%%", 100 * rate) else "NA"
  marked <- Filter(
    function(x) identical(x$status, "unsupported_marked"),
    verification$claims %||% list()
  )
  lines <- c(
    "<hr/>\n",
    paste0("<h2>", .report_escape_html(ui$verification), "</h2>\n"),
    "<ul>\n",
    sprintf(
      "<li>%s: %s</li>\n",
      .report_escape_html(ui$claims_checked),
      verification$n_claims_checked %||% verification$n_checked %||% 0L
    ),
    sprintf(
      "<li>%s: %s</li>\n",
      .report_escape_html(ui$supported),
      verification$n_supported %||% 0L
    ),
    sprintf(
      "<li>%s: %s</li>\n",
      .report_escape_html(ui$unsupported),
      verification$n_unsupported_marked %||% verification$n_marked %||% 0L
    ),
    sprintf(
      "<li>%s: %s</li>\n",
      .report_escape_html(ui$congruence),
      rate_txt
    ),
    "</ul>\n"
  )
  if (length(marked)) {
    lines <- c(
      lines,
      paste0("<h3>", .report_escape_html(ui$marked_claims), "</h3>\n"),
      "<ul>\n",
      vapply(marked, function(m) {
        paste0("<li>⚠️ ", .report_escape_html(m$text), "</li>\n")
      }, character(1L)),
      "</ul>\n"
    )
  }
  paste(lines, collapse = "")
}

#' Wrap body fragments in a minimal HTML document
#' @keywords internal
.report_html_document <- function(body_html, title = "lazyGas AI report") {
  paste0(
    "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n",
    "<meta charset=\"utf-8\"/>\n",
    "<title>", .report_escape_html(title), "</title>\n",
    "<style>\n",
    "body{font-family:system-ui,sans-serif;margin:1.5rem;line-height:1.45;}\n",
    "table{border-collapse:collapse;}\n",
    "th,td{border:1px solid #ccc;padding:0.35rem 0.5rem;white-space:nowrap;}\n",
    ".candidate-table-scroll{max-width:100%;}\n",
    "code{font-size:0.9em;}\n",
    "</style>\n</head>\n<body>\n",
    body_html,
    "\n</body>\n</html>\n"
  )
}
