################################################################################
# Span grounding for free-text claims (idea 1)

#' Split free text into candidate spans
#' @export
splitEvidenceSpans <- function(text) {
  text <- paste(as.character(text %||% character()), collapse = " ")
  if (!nzchar(trimws(text))) {
    return(character())
  }
  parts <- unlist(strsplit(text, "(?<=[.!?。；;])\\s+", perl = TRUE), use.names = FALSE)
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]
  # also keep semicolon chunks if still long
  unique(parts)
}

#' Keep only claims whose text is a substring of an original span
#'
#' @param claims Character vector of claim strings (or list with `$text`).
#' @param spans Character vector from [splitEvidenceSpans()].
#' @param ignore_case Logical.
#' @return list(kept, discarded, span_hit_rate)
#' @export
groundClaimsToSpans <- function(claims, spans, ignore_case = TRUE) {
  if (is.list(claims) && !is.null(claims[[1L]]) && is.list(claims[[1L]])) {
    claim_txt <- vapply(claims, function(c) as.character(c$text %||% "")[1L], character(1L))
  } else {
    claim_txt <- as.character(claims %||% character())
  }
  spans <- as.character(spans %||% character())
  if (ignore_case) {
    spans_cmp <- tolower(spans)
  } else {
    spans_cmp <- spans
  }
  kept <- character()
  discarded <- character()
  for (cl in claim_txt) {
    if (!nzchar(trimws(cl))) {
      next
    }
    needle <- if (ignore_case) tolower(cl) else cl
    hit <- any(vapply(spans_cmp, function(sp) grepl(needle, sp, fixed = TRUE), logical(1L))) ||
      any(vapply(spans_cmp, function(sp) grepl(sp, needle, fixed = TRUE) && nchar(sp) >= 12, logical(1L)))
    # prefer claim contained in a span
    hit <- any(vapply(spans_cmp, function(sp) {
      grepl(needle, sp, fixed = TRUE) || identical(needle, sp)
    }, logical(1L)))
    if (hit) {
      kept <- c(kept, cl)
    } else {
      discarded <- c(discarded, cl)
    }
  }
  n <- length(kept) + length(discarded)
  list(
    kept = kept,
    discarded = discarded,
    span_hit_rate = if (n) length(kept) / n else NA_real_,
    zero_hit = length(kept) == 0L && length(discarded) > 0L
  )
}
