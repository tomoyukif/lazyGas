################################################################################
# Dense retrieval query enrichment (idea 4 route A). No composite channel B.

#' Filter dense neighbors before adding to related_phrases / words
#'
#' Pipeline: candidates -> absolute similarity threshold -> LLM keep/reject
#' (ambiguous -> reject) -> survivors only.
#'
#' @param candidates data.frame with columns \code{phrase}, \code{similarity}.
#' @param trait_query Character trait query.
#' @param similarity_threshold Absolute cutoff (default 0.55).
#' @param llm Optional LLM settings; if NULL, only threshold is applied.
#' @return list(kept, rejected, stage_counts) for M9.
#' @export
filterDenseQueryCandidates <- function(candidates,
                                       trait_query,
                                       similarity_threshold = 0.55,
                                       llm = NULL) {
  if (is.null(candidates) || !nrow(candidates)) {
    return(list(
      kept = character(),
      rejected = character(),
      stage_counts = c(top_k = 0L, after_threshold = 0L, after_llm = 0L)
    ))
  }
  stopifnot(all(c("phrase", "similarity") %in% names(candidates)))
  top_k <- nrow(candidates)
  thr <- as.numeric(similarity_threshold)[1L]
  after_thr <- candidates[as.numeric(candidates$similarity) >= thr, , drop = FALSE]
  if (!nrow(after_thr)) {
    return(list(
      kept = character(),
      rejected = as.character(candidates$phrase),
      stage_counts = c(
        top_k = top_k,
        after_threshold = 0L,
        after_llm = 0L
      )
    ))
  }
  if (is.null(llm)) {
    return(list(
      kept = as.character(after_thr$phrase),
      rejected = setdiff(as.character(candidates$phrase), as.character(after_thr$phrase)),
      stage_counts = c(
        top_k = as.integer(top_k),
        after_threshold = nrow(after_thr),
        after_llm = nrow(after_thr)
      )
    ))
  }
  # Batch LLM keep/reject; ambiguous -> reject
  sys <- paste(
    "Decide if each phrase is a true paraphrase / closely related wording",
    "of the trait query. Return JSON {\"decisions\":[{\"phrase\":\"...\",",
    "\"decision\":\"keep\"|\"reject\"}]}. If unsure, reject."
  )
  user <- paste0(
    "Trait query: ", trait_query, "\nCandidates:\n",
    jsonlite::toJSON(as.character(after_thr$phrase), auto_unbox = TRUE)
  )
  raw <- tryCatch(
    llmChat(
      messages = list(
        list(role = "system", content = sys),
        list(role = "user", content = user)
      ),
      model = llm$model,
      base_url = llm$base_url,
      json_mode = TRUE,
      timeout = llm$timeout %||% 120
    ),
    error = function(e) NULL
  )
  kept <- character()
  if (!is.null(raw)) {
    parsed <- tryCatch(jsonlite::fromJSON(raw, simplifyVector = FALSE), error = function(e) NULL)
    dec <- parsed$decisions %||% list()
    for (d in dec) {
      if (identical(as.character(d$decision %||% "reject")[1L], "keep")) {
        kept <- c(kept, as.character(d$phrase %||% "")[1L])
      }
    }
    kept <- kept[nzchar(kept)]
  }
  list(
    kept = unique(kept),
    rejected = setdiff(as.character(candidates$phrase), unique(kept)),
    stage_counts = c(
      top_k = as.integer(top_k),
      after_threshold = nrow(after_thr),
      after_llm = length(unique(kept))
    )
  )
}

#' Attach kept phrases to a PhenotypeQuery as weak related/words only
#' @export
enrichQueryWithDensePhrases <- function(query, phrases) {
  if (!inherits(query, "PhenotypeQuery")) {
    stop("'query' must be PhenotypeQuery.", call. = FALSE)
  }
  phrases <- unique(as.character(phrases %||% character()))
  phrases <- phrases[nzchar(phrases)]
  if (!length(phrases)) {
    return(query)
  }
  # Never auto-promote to action_phrases (idea 4)
  rel <- query$related_phrases %||% list()
  for (p in phrases) {
    rel[[length(rel) + 1L]] <- list(phrase = p, source = "dense_retrieval")
  }
  query$related_phrases <- rel
  words <- unique(c(query$words %||% character(), phrases))
  query$words <- words
  query
}
