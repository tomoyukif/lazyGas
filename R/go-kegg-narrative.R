################################################################################
# GO/KEGG narrative enrichment only (idea 8 / E5-E6 / metric M14)
#
# Contract
# - Only IDs present in the annotation table are used (no gene-set discovery).
# - Shallow GO ancestor expansion (hop limit from config \code{go_ancestor_hops},
#   default 2) and a simple trait-token overlap score are computed in code and
#   passed to the LLM for E5/E6 prose only.
# - NOTHING here feeds composite_score / rank_within_peak (no ranking channel).
# - If go-basic.obo is missing locally, it is downloaded once into the ID cache
#   (same URL as GO name maps) when \code{download = TRUE}. Failure to fetch
#   skips expansion (\code{skipped_no_obo}) and keeps table IDs as-is.
# - KEGG has no hierarchy file in the package: only IDs + trait overlap.

.GO_BASIC_OBO_URL <- "http://current.geneontology.org/ontology/go-basic.obo"

.GO_ANCESTOR_HOPS_DEFAULT <- 2L

# Broad terms counted as "generic" for the M14 generic-term hit rate.
.GO_GENERIC_IDS <- c(
  "GO:0008150", "GO:0003674", "GO:0005575", "GO:0005488", "GO:0003824",
  "GO:0009987", "GO:0008152", "GO:0065007", "GO:0050789", "GO:0050896",
  "GO:0110165", "GO:0005623", "GO:0005622", "GO:0005737", "GO:0043226",
  "GO:0043227", "GO:0043229", "GO:0043231", "GO:0016020", "GO:0044237",
  "GO:0044238", "GO:0071704", "GO:0032501", "GO:0032502", "GO:0051179",
  "GO:0051234", "GO:0005515"
)

.go_graph_env <- new.env(parent = emptyenv())

#' Locate go-basic.obo (optional one-shot download into ID cache)
#'
#' @param download If \code{TRUE} and the file is missing, fetch from Gene
#'   Ontology current release into \code{.lazygas_id_cache_dir()}.
#' @keywords internal
.go_obo_file <- function(cache_dir = NULL, obo_path = NULL, download = TRUE) {
  if (!is.null(obo_path) && nzchar(as.character(obo_path)[1L]) &&
      file.exists(obo_path)) {
    return(path.expand(as.character(obo_path)[1L]))
  }
  cand <- file.path(.lazygas_id_cache_dir(cache_dir), "go-basic.obo")
  if (file.exists(cand) && isTRUE(file.info(cand)$size > 0)) {
    return(cand)
  }
  if (!isTRUE(download)) {
    return(NULL)
  }
  message("Downloading go-basic.obo for ancestor expansion...")
  if (!.lazygas_download_file(.GO_BASIC_OBO_URL, cand, mode = "wb")) {
    warning(
      "Failed to download go-basic.obo; GO ancestor expansion skipped.",
      call. = FALSE
    )
    return(NULL)
  }
  cand
}

#' Parse go-basic.obo into parent links (is_a, part_of) and names
#'
#' Result is cached per file (path, size, mtime).
#' @return list(parents = named list id -> parent ids, names = named character)
#' @keywords internal
.go_obo_graph <- function(path) {
  info <- file.info(path)
  key <- paste(normalizePath(path, mustWork = FALSE), info$size, info$mtime)
  if (!is.null(.go_graph_env[[key]])) {
    return(.go_graph_env[[key]])
  }
  lines <- readLines(path, warn = FALSE)
  grp <- cumsum(startsWith(lines, "["))
  term_grp <- grp[lines == "[Term]"]
  in_term <- grp %in% term_grp & !startsWith(lines, "[")
  id_idx <- which(in_term & startsWith(lines, "id: "))
  if (!length(id_idx)) {
    return(NULL)
  }
  ids <- .normalize_go_id(sub("^id:\\s*", "", lines[id_idx]))
  id_by_grp <- setNames(ids, as.character(grp[id_idx]))
  nm_idx <- which(in_term & startsWith(lines, "name: "))
  nm <- setNames(
    sub("^name:\\s*", "", lines[nm_idx]),
    id_by_grp[as.character(grp[nm_idx])]
  )
  par_idx <- which(
    in_term & (startsWith(lines, "is_a: ") | startsWith(lines, "relationship: part_of "))
  )
  par_txt <- regmatches(lines[par_idx], regexpr("GO:[0-9]+", lines[par_idx]))
  parents <- list()
  if (length(par_txt) == length(par_idx) && length(par_idx)) {
    parents <- split(
      .normalize_go_id(par_txt),
      id_by_grp[as.character(grp[par_idx])]
    )
  }
  graph <- list(parents = parents, names = nm[!duplicated(names(nm))])
  assign(key, graph, envir = .go_graph_env)
  graph
}

#' Shallow ancestors (BFS, shortest hop) for GO IDs
#'
#' @param ids GO IDs (normalized).
#' @param graph From [.go_obo_graph()].
#' @param max_hops Integer hop limit (>= 0; 0 = no expansion).
#' @return data.frame(id, ancestor, hops); ancestors are never the term itself.
#' @keywords internal
.go_ancestors <- function(ids, graph, max_hops = .GO_ANCESTOR_HOPS_DEFAULT) {
  out <- data.frame(
    id = character(), ancestor = character(), hops = integer(),
    stringsAsFactors = FALSE
  )
  max_hops <- max(0L, as.integer(max_hops)[1L])
  if (!length(ids) || is.null(graph) || max_hops < 1L) {
    return(out)
  }
  rows <- list()
  for (id in unique(ids)) {
    seen <- id
    frontier <- id
    for (h in seq_len(max_hops)) {
      nxt <- unique(unlist(graph$parents[frontier], use.names = FALSE))
      nxt <- setdiff(nxt, seen)
      if (!length(nxt)) {
        break
      }
      rows[[length(rows) + 1L]] <- data.frame(
        id = id, ancestor = nxt, hops = h, stringsAsFactors = FALSE
      )
      seen <- c(seen, nxt)
      frontier <- nxt
    }
  }
  if (length(rows)) {
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
  }
  out
}

#' Trait-token overlap (computed in code; narrative input only)
#'
#' Fraction of trait content tokens (plural-stripped) found in the labels.
#' @param labels Character labels (GO / KEGG names).
#' @param trait_text Trait description.
#' @return list(score, band, matched_tokens, n_trait_tokens). \code{score} is
#'   \code{NA} when the trait has no content tokens.
#' @keywords internal
.trait_overlap <- function(labels, trait_text) {
  tok <- function(x) {
    t <- strsplit(.span_normalize(paste(x, collapse = " ")), " ", fixed = TRUE)[[1L]]
    stop_w <- c("trait", "content", "level", "levels", "with", "from", "that", "this")
    t <- t[nchar(t) >= 3L & !t %in% stop_w]
    t <- ifelse(nchar(t) > 3L, sub("s$", "", t), t)
    unique(t)
  }
  tt <- tok(as.character(trait_text %||% ""))
  if (!length(tt)) {
    return(list(
      score = NA_real_, band = "not_available",
      matched_tokens = character(), n_trait_tokens = 0L
    ))
  }
  lt <- tok(as.character(labels %||% character()))
  hit <- tt[tt %in% lt]
  score <- length(hit) / length(tt)
  list(
    score = round(score, 2),
    band = if (score <= 0) "none" else if (score < 0.34) "low"
    else if (score < 0.67) "moderate" else "high",
    matched_tokens = hit,
    n_trait_tokens = length(tt)
  )
}

#' GO narrative enrichment for one gene (ancestors + trait overlap + M14 meta)
#'
#' @param go_ids Normalized GO IDs from the annotation table.
#' @param term_names Resolved term names (own labels).
#' @param trait_text Trait description.
#' @param hops Hop limit (default 2).
#' @param generic_ids IDs counted as generic (default \code{.GO_GENERIC_IDS}).
#' @return list(ancestor_terms, trait_overlap, meta). \code{meta$expansion} is
#'   \code{ok}, \code{skipped_no_ids}, \code{skipped_no_obo} or
#'   \code{skipped_hops_zero}.
#' @keywords internal
.go_enrich_narrative <- function(go_ids,
                                 term_names,
                                 trait_text = NULL,
                                 cache_dir = NULL,
                                 obo_path = NULL,
                                 hops = .GO_ANCESTOR_HOPS_DEFAULT,
                                 generic_ids = NULL,
                                 download = TRUE) {
  hops <- as.integer(hops %||% .GO_ANCESTOR_HOPS_DEFAULT)[1L]
  generic_ids <- generic_ids %||% .GO_GENERIC_IDS
  go_ids <- unique(as.character(go_ids %||% character()))
  go_ids <- go_ids[nzchar(go_ids)]
  meta <- list(
    source = "go", expansion = "ok", hop_limit = hops, n_ids = length(go_ids),
    n_ancestors = 0L, hop_sum = 0L, hop_max = 0L, n_generic = 0L,
    trait_overlap_direct = NA_real_, trait_overlap_expanded = NA_real_
  )
  anc_out <- list()
  direct <- .trait_overlap(term_names, trait_text)
  meta$trait_overlap_direct <- direct$score
  overlap <- list(
    score_direct = direct$score, band_direct = direct$band,
    matched_tokens = as.list(direct$matched_tokens)
  )
  skip <- function(why) {
    meta$expansion <<- why
    list(ancestor_terms = anc_out, trait_overlap = overlap, meta = meta)
  }
  if (!length(go_ids)) {
    return(skip("skipped_no_ids"))
  }
  if (hops < 1L) {
    return(skip("skipped_hops_zero"))
  }
  obo <- .go_obo_file(cache_dir, obo_path, download = download)
  graph <- if (!is.null(obo)) {
    tryCatch(.go_obo_graph(obo), error = function(e) NULL)
  } else {
    NULL
  }
  if (is.null(graph)) {
    return(skip("skipped_no_obo"))
  }
  anc <- .go_ancestors(go_ids, graph, max_hops = hops)
  if (nrow(anc)) {
    # one row per ancestor (shortest hop over this gene's IDs)
    anc <- anc[order(anc$hops), , drop = FALSE]
    anc <- anc[!duplicated(anc$ancestor) & !anc$ancestor %in% go_ids, , drop = FALSE]
  }
  is_gen <- anc$ancestor %in% generic_ids
  meta$n_ancestors <- nrow(anc)
  meta$hop_sum <- as.integer(sum(anc$hops))
  meta$hop_max <- if (nrow(anc)) as.integer(max(anc$hops)) else 0L
  meta$n_generic <- as.integer(sum(is_gen))
  spec <- anc[!is_gen, , drop = FALSE]
  anc_names <- unname(graph$names[spec$ancestor])
  keep <- !is.na(anc_names) & nzchar(anc_names)
  spec <- spec[keep, , drop = FALSE]
  anc_names <- anc_names[keep]
  # cap the LLM-facing list; generic ancestors are counted but not narrated
  cap <- min(nrow(spec), 20L)
  anc_out <- lapply(seq_len(cap), function(i) {
    list(go_id = spec$ancestor[i], name = anc_names[i], hops = spec$hops[i])
  })
  exp_score <- .trait_overlap(c(term_names, anc_names), trait_text)
  meta$trait_overlap_expanded <- exp_score$score
  overlap$score_with_ancestors <- exp_score$score
  overlap$band_with_ancestors <- exp_score$band
  list(ancestor_terms = anc_out, trait_overlap = overlap, meta = meta)
}

#' KEGG narrative enrichment (ID + trait overlap only; no hierarchy offline)
#' @keywords internal
.kegg_enrich_narrative <- function(entry_names, kegg_ids = character(),
                                   trait_text = NULL) {
  ov <- .trait_overlap(entry_names, trait_text)
  list(
    trait_overlap = list(
      score_direct = ov$score, band_direct = ov$band,
      matched_tokens = as.list(ov$matched_tokens)
    ),
    meta = list(
      source = "kegg",
      expansion = if (length(kegg_ids)) "not_available_no_hierarchy" else "skipped_no_ids",
      n_ids = length(kegg_ids),
      trait_overlap_direct = ov$score
    )
  )
}

#' Meta for a gene with no GO / KEGG payload
#' @keywords internal
.go_kegg_meta_skipped <- function(source) {
  list(source = source, expansion = "skipped_no_terms", n_ids = 0L)
}

#' Aggregate GO/KEGG enrichment metadata for run_metadata (M14)
#'
#' @param go_metas List of per-gene GO metas.
#' @param kegg_metas List of per-gene KEGG metas.
#' @param hops Configured hop limit.
#' @keywords internal
.go_kegg_enrichment_aggregate <- function(go_metas, kegg_metas = list(),
                                          hops = .GO_ANCESTOR_HOPS_DEFAULT) {
  go_metas <- Filter(Negate(is.null), go_metas %||% list())
  kegg_metas <- Filter(Negate(is.null), kegg_metas %||% list())
  num <- function(metas, f) {
    vapply(metas, function(m) as.numeric(m[[f]] %||% 0)[1L], numeric(1L))
  }
  exp_status <- vapply(go_metas, function(m) as.character(m$expansion %||% "?")[1L],
                       character(1L))
  n_anc <- sum(num(go_metas, "n_ancestors"))
  ov_d <- num(go_metas, "trait_overlap_direct")
  ov_e <- num(go_metas, "trait_overlap_expanded")
  mean_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }
  kegg_ov <- num(kegg_metas, "trait_overlap_direct")
  list(
    ranking_channel = FALSE,
    go_hop_limit = as.integer(hops)[1L],
    go_n_genes = length(go_metas),
    go_n_genes_expanded = sum(exp_status == "ok"),
    go_n_genes_skipped_no_obo = sum(exp_status == "skipped_no_obo"),
    go_n_ancestors = as.integer(n_anc),
    go_mean_hops_used = if (n_anc > 0) sum(num(go_metas, "hop_sum")) / n_anc else NA_real_,
    go_max_hops_used = if (length(go_metas)) as.integer(max(num(go_metas, "hop_max"))) else 0L,
    go_generic_hit_rate = if (n_anc > 0) sum(num(go_metas, "n_generic")) / n_anc else NA_real_,
    go_mean_trait_overlap_direct = mean_or_na(ov_d),
    go_mean_trait_overlap_expanded = mean_or_na(ov_e),
    kegg_n_genes = length(kegg_metas),
    kegg_expansion = "not_available_no_hierarchy",
    kegg_mean_trait_overlap_direct = mean_or_na(kegg_ov)
  )
}
