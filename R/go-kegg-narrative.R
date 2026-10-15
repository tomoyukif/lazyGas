################################################################################
# GO/KEGG narrative enrichment only (idea 8). Never feeds composite_score.

#' Shallow GO ancestor expansion for narrative context
#'
#' Without an OBO graph installed, returns IDs unchanged and records zero hops.
#'
#' @param go_ids Character GO IDs.
#' @param max_hops Integer hop limit (default 2).
#' @param generic_ids IDs treated as too generic (counted for M14).
#' @return list(ids, hops_used, generic_hit_rate, expanded)
#' @export
expandGoAncestorsShallow <- function(go_ids,
                                     max_hops = 2L,
                                     generic_ids = c("GO:0008150", "GO:0003674", "GO:0005575")) {
  ids <- unique(as.character(go_ids %||% character()))
  ids <- ids[nzchar(ids)]
  max_hops <- max(0L, as.integer(max_hops)[1L])
  # OBO optional; v1 records metadata without requiring ontologydata/ontologyIndex
  expanded <- ids
  hops_used <- 0L
  generic_hits <- sum(ids %in% generic_ids)
  list(
    ids = expanded,
    hops_used = hops_used,
    max_hops = max_hops,
    generic_hit_rate = if (length(ids)) generic_hits / length(ids) else NA_real_,
    expanded = FALSE,
    note = "OBO not loaded; narrative uses table IDs only"
  )
}

#' Simple trait-token overlap against GO/KEGG label strings
#' @export
pathwayTraitOverlapScore <- function(labels, trait_text) {
  labels <- tolower(paste(as.character(labels %||% character()), collapse = " "))
  trait <- tolower(as.character(trait_text %||% "")[1L])
  if (!nzchar(labels) || !nzchar(trait)) {
    return(0)
  }
  toks <- unique(unlist(strsplit(trait, "[^a-z0-9]+")))
  toks <- toks[nchar(toks) >= 4L]
  if (!length(toks)) {
    return(0)
  }
  hits <- sum(vapply(toks, function(t) grepl(t, labels, fixed = TRUE), logical(1L)))
  hits / length(toks)
}
