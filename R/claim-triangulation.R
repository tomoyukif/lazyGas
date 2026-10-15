################################################################################
# Source-claim triangulation table (idea 2). Separate from view-conflict table.

#' Load claim-key vocabulary
#' @param path Optional YAML path.
#' @return List with version and keys data.frame.
#' @export
loadClaimKeyVocab <- function(path = NULL) {
  if (is.null(path) || !nzchar(as.character(path)[1L])) {
    path <- system.file("config", "claim_keys.yaml", package = "lazyGas")
    if (!nzchar(path) || !file.exists(path)) {
      path <- file.path("inst", "config", "claim_keys.yaml")
    }
  }
  path <- path.expand(as.character(path)[1L])
  if (!file.exists(path)) {
    stop("claim_keys.yaml not found: ", path, call. = FALSE)
  }
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required.", call. = FALSE)
  }
  raw <- yaml::read_yaml(path)
  keys <- raw$keys %||% list()
  df <- data.frame(
    key_id = vapply(keys, function(k) as.character(k$id %||% ""), character(1L)),
    channel = vapply(keys, function(k) as.character(k$channel %||% ""), character(1L)),
    description = vapply(keys, function(k) as.character(k$description %||% ""), character(1L)),
    stringsAsFactors = FALSE
  )
  df <- df[nzchar(df$key_id), , drop = FALSE]
  list(version = as.character(raw$version %||% "1")[1L], path = path, keys = df)
}

#' Build gene × claim-key status table from coded evidence / scores
#'
#' @param gene_rows data.frame with Gene_ID and score_* / HIGH / resolution etc.
#' @param coded_by_gene Named list of coded lists from E (optional).
#' @param active_sources Active ranking sources (annotation/expression opt-in).
#' @param vocab Output of [loadClaimKeyVocab()].
#' @return data.frame: Gene_ID, key_id, channel, status, note
#' @export
buildClaimTriangulation <- function(gene_rows,
                                    coded_by_gene = NULL,
                                    active_sources = NULL,
                                    vocab = NULL) {
  if (is.null(vocab)) {
    vocab <- loadClaimKeyVocab()
  }
  if (is.null(gene_rows) || !nrow(gene_rows) || !"Gene_ID" %in% names(gene_rows)) {
    return(data.frame(
      Gene_ID = character(),
      key_id = character(),
      channel = character(),
      status = character(),
      note = character(),
      stringsAsFactors = FALSE
    ))
  }
  sources <- as.character(active_sources %||% character())
  keys <- vocab$keys
  out <- list()
  for (i in seq_len(nrow(gene_rows))) {
    gid <- as.character(gene_rows$Gene_ID[i])
    row <- as.list(gene_rows[i, , drop = FALSE])
    coded <- if (!is.null(coded_by_gene) && gid %in% names(coded_by_gene)) {
      coded_by_gene[[gid]]
    } else {
      list()
    }
    for (j in seq_len(nrow(keys))) {
      kid <- keys$key_id[j]
      ch <- keys$channel[j]
      st <- .claim_status_for_key(kid, ch, row, coded, sources)
      out[[length(out) + 1L]] <- data.frame(
        Gene_ID = gid,
        key_id = kid,
        channel = ch,
        status = st$status,
        note = st$note,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

#' @keywords internal
.claim_num <- function(row, key, default = 0) {
  v <- suppressWarnings(as.numeric(row[[key]] %||% default)[1L])
  if (!is.finite(v)) default else v
}

#' @keywords internal
.claim_status_for_key <- function(key_id, channel, row, coded, active_sources) {
  inactive <- function() {
    list(status = "unknown", note = paste0(channel, " not active / no data"))
  }
  # when active_sources empty, treat core channels as available from scores
  has <- function(src) {
    if (!length(active_sources)) {
      return(TRUE)
    }
    src %in% active_sources ||
      (src == "gwas" && any(c("gwas_dist", "gwas_peak") %in% active_sources))
  }

  if (identical(key_id, "near_lead")) {
    if (!has("gwas_dist") && !has("gwas")) {
      return(inactive())
    }
    v <- .claim_num(row, "score_gwas_dist")
    if (v >= 0.7) {
      return(list(status = "support", note = sprintf("score_gwas_dist=%.3f", v)))
    }
    if (v <= 0) {
      return(list(status = "absent", note = "score_gwas_dist≈0"))
    }
    return(list(status = "unknown", note = sprintf("weak dist score=%.3f", v)))
  }
  if (identical(key_id, "strong_peak_assoc")) {
    if (!has("gwas_peak") && !has("gwas")) {
      return(inactive())
    }
    v <- .claim_num(row, "score_gwas_peak")
    if (v >= 0.7) {
      return(list(status = "support", note = sprintf("score_gwas_peak=%.3f", v)))
    }
    if (v <= 0) {
      return(list(status = "absent", note = "score_gwas_peak≈0"))
    }
    return(list(status = "unknown", note = sprintf("mid peak score=%.3f", v)))
  }
  if (identical(key_id, "high_impact_variant")) {
    if (!has("snpeff")) {
      return(inactive())
    }
    hi <- .claim_num(row, "HIGH")
    if (!hi && !is.null(coded$high_effects) && length(coded$high_effects)) {
      hi <- 1
    }
    if (hi > 0 || .claim_num(row, "score_snpeff") >= 1) {
      return(list(status = "support", note = "HIGH impact present"))
    }
    return(list(status = "absent", note = "no HIGH impact"))
  }
  if (identical(key_id, "moderate_impact_variant")) {
    if (!has("snpeff")) {
      return(inactive())
    }
    if (.claim_num(row, "HIGH") > 0) {
      return(list(status = "support", note = "HIGH implies stronger than MODERATE"))
    }
    if (.claim_num(row, "MODERATE") > 0 || .claim_num(row, "score_snpeff") >= 0.5) {
      return(list(status = "support", note = "MODERATE impact present"))
    }
    return(list(status = "absent", note = "no MODERATE/HIGH"))
  }
  if (identical(key_id, "annotation_trait_match")) {
    if (length(active_sources) && !"annotation" %in% active_sources) {
      return(inactive())
    }
    v <- .claim_num(row, "score_annotation")
    if (v >= 0.5) {
      return(list(status = "support", note = sprintf("score_annotation=%.3f", v)))
    }
    if (v <= 0) {
      return(list(status = "absent", note = "no annotation score"))
    }
    return(list(status = "unknown", note = sprintf("weak annotation=%.3f", v)))
  }
  if (identical(key_id, "tissue_expression_match")) {
    if (length(active_sources) && !"expression" %in% active_sources) {
      return(inactive())
    }
    v <- .claim_num(row, "score_expression")
    if (v > 0) {
      return(list(status = "support", note = sprintf("score_expression=%.3f", v)))
    }
    return(list(status = "absent", note = "no expression score"))
  }
  if (identical(key_id, "go_term_present")) {
    go <- coded$go_ids %||% coded$EGGNog_GOs %||% NULL
    if (is.null(go) || !length(go) || (is.character(go) && !any(nzchar(go)))) {
      return(list(status = "absent", note = "no GO ids in coded evidence"))
    }
    return(list(status = "support", note = "GO ids present"))
  }
  if (identical(key_id, "kegg_pathway_present")) {
    kg <- coded$kegg_ids %||% coded$EGGNog_KEGG_Pathway %||% NULL
    if (is.null(kg) || !length(kg) || (is.character(kg) && !any(nzchar(kg)))) {
      return(list(status = "absent", note = "no KEGG ids in coded evidence"))
    }
    return(list(status = "support", note = "KEGG ids present"))
  }
  if (identical(key_id, "in_credible_set_locus")) {
    if (isTRUE(coded$in_cs %||% FALSE) || isTRUE(row$in_cs %||% FALSE)) {
      return(list(status = "support", note = "intersects CS locus"))
    }
    if (length(active_sources) && !"finemap" %in% active_sources) {
      return(list(status = "unknown", note = "finemap not active"))
    }
    return(list(status = "unknown", note = "CS membership not coded"))
  }
  if (identical(key_id, "multi_gene_mapping")) {
    res <- as.character(coded$resolution %||% row$resolution %||% "")[1L]
    if (identical(res, "low") || identical(res, "multi")) {
      return(list(status = "support", note = paste0("resolution=", res)))
    }
    if (nzchar(res)) {
      return(list(status = "absent", note = paste0("resolution=", res)))
    }
    return(list(status = "unknown", note = "resolution unknown"))
  }
  list(status = "unknown", note = "unhandled key")
}

#' Claim-table coverage: fraction of cells not absent/unknown (M8)
#' @export
claimTriangulationCoverage <- function(claim_df) {
  if (is.null(claim_df) || !nrow(claim_df)) {
    return(NA_real_)
  }
  st <- as.character(claim_df$status)
  mean(st %in% c("support", "contradict"), na.rm = TRUE)
}

#' HTML fixed frame for claim triangulation (separate from view conflicts)
#' @export
formatClaimTriangulationHtml <- function(claim_df, max_rows = 80L) {
  if (is.null(claim_df) || !nrow(claim_df)) {
    return("<p class=\"lazygas-claim-table\">(no claim triangulation)</p>\n")
  }
  esc <- function(z) {
    z <- as.character(z)
    z <- gsub("&", "&amp;", z, fixed = TRUE)
    z <- gsub("<", "&lt;", z, fixed = TRUE)
    z <- gsub(">", "&gt;", z, fixed = TRUE)
    z
  }
  df <- claim_df
  if (nrow(df) > max_rows) {
    df <- df[seq_len(as.integer(max_rows)), , drop = FALSE]
  }
  rows <- apply(df, 1L, function(r) {
    paste0(
      "<tr><td>", esc(r[["Gene_ID"]]), "</td><td>", esc(r[["key_id"]]),
      "</td><td>", esc(r[["channel"]]), "</td><td>", esc(r[["status"]]),
      "</td><td>", esc(r[["note"]]), "</td></tr>"
    )
  })
  paste0(
    "<div class=\"lazygas-claim-table\">\n",
    "<table>\n<thead><tr><th>Gene_ID</th><th>claim_key</th><th>channel</th>",
    "<th>status</th><th>note</th></tr></thead>\n<tbody>\n",
    paste(rows, collapse = "\n"),
    "\n</tbody></table>\n</div>\n"
  )
}
