################################################################################
# Cross-trait memory (idea 10). Opt-in; does not expand default sources.

#' Load external trait memory (opt-in)
#' @param path JSON/YAML path. NULL -> empty memory.
#' @export
loadTraitMemory <- function(path = NULL) {
  if (is.null(path) || !nzchar(as.character(path)[1L])) {
    return(list(enabled = FALSE, entries = list(), schema_keys = character()))
  }
  path <- path.expand(as.character(path)[1L])
  if (!file.exists(path)) {
    warning("trait memory path not found: ", path, call. = FALSE)
    return(list(enabled = FALSE, entries = list(), schema_keys = character()))
  }
  raw <- if (grepl("\\.ya?ml$", path, ignore.case = TRUE)) {
    yaml::read_yaml(path)
  } else {
    jsonlite::fromJSON(path, simplifyVector = FALSE)
  }
  list(
    enabled = TRUE,
    path = path,
    schema_keys = as.character(raw$schema_keys %||% character()),
    entries = raw$entries %||% list(),
    weight_nudge_max = as.numeric(raw$weight_nudge_max %||% 0.05)[1L]
  )
}

#' Apply memory prior to weights without adding sources
#'
#' @param weights Named numeric weights.
#' @param sources Active sources (unchanged).
#' @param memory Output of [loadTraitMemory()].
#' @param trait_class Optional trait class key.
#' @return list(weights, sources, applied, note)
#' @export
applyTraitMemoryPrior <- function(weights, sources, memory, trait_class = NULL) {
  sources <- as.character(sources)
  w <- weights
  if (is.null(memory) || !isTRUE(memory$enabled)) {
    return(list(weights = w, sources = sources, applied = FALSE, note = "memory_off"))
  }
  # Never auto-add sources beyond the caller's set (idea 10)
  nudge <- memory$weight_nudge_max %||% 0.05
  applied <- FALSE
  note <- "no matching entry"
  for (ent in memory$entries %||% list()) {
    if (!is.null(trait_class) && !identical(as.character(ent$trait_class %||% ""), trait_class)) {
      next
    }
    pref <- ent$preferred_sources %||% character()
    pref <- intersect(as.character(pref), sources)
    if (length(pref) && !is.null(names(w))) {
      for (s in pref) {
        if (s %in% names(w)) {
          w[[s]] <- as.numeric(w[[s]]) + nudge
          applied <- TRUE
        }
      }
      note <- "weight_nudge"
      break
    }
  }
  # renormalize over active sources only
  if (applied && length(w)) {
    keep <- intersect(names(w), sources)
    if (length(keep)) {
      w[keep] <- pmax(as.numeric(w[keep]), 0)
      s <- sum(as.numeric(w[keep]))
      if (is.finite(s) && s > 0) {
        w[keep] <- as.numeric(w[keep]) / s
      }
    }
  }
  list(weights = w, sources = sources, applied = applied, note = note)
}
