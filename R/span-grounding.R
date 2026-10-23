################################################################################
# Span grounding for free-text claims (idea 1 / E1 / metric M1)
#
# Contract
# - Free-description cells are split into sentence-ish candidate spans
#   (S1, S2, ... by position). Candidates are recorded in the E1 payload even
#   even before LLM claims are produced.
# - When the LLM structures claims, each claim must quote a verbatim substring
#   (after case / punctuation / whitespace normalization) of one candidate span.
#   Claims whose quote is missing from the original text are discarded.
# - Zero-hit behavior: no candidate span -> status "no_span" and an ungrounded
#   note. When spans exist but no claim is kept, the paragraph quotes those
#   spans (status "annotation_summary") so the annotation description remains.

#' Split free text into candidate spans (sentence-ish)
#'
#' @param text Character vector (cells of free-description columns).
#' @return Character vector of unique spans; span IDs are \code{S1}, \code{S2},
#'   ... by position.
#' @keywords internal
splitEvidenceSpans <- function(text) {
  text <- as.character(text %||% character())
  text <- text[!is.na(text) & nzchar(trimws(text))]
  if (!length(text)) {
    return(character())
  }
  out <- character()
  for (chunk in text) {
    parts <- unlist(
      strsplit(chunk, "(?<=[.!?\u3002\uff1f\uff01;\uff1b])\\s+", perl = TRUE),
      use.names = FALSE
    )
    parts <- trimws(parts)
    parts <- parts[nzchar(parts)]
    out <- c(out, if (length(parts)) parts else trimws(chunk))
  }
  unique(out)
}

#' Span IDs for a span vector
#' @keywords internal
.span_ids <- function(spans) {
  if (!length(spans)) {
    return(character())
  }
  paste0("S", seq_along(spans))
}

#' Normalize text for span matching (case / punctuation / whitespace)
#' @keywords internal
.span_normalize <- function(x) {
  x <- tolower(as.character(x))
  x <- gsub("[^\\p{L}\\p{N}]+", " ", x, perl = TRUE)
  trimws(gsub("\\s+", " ", x))
}

#' Content tokens of a claim (used for the weak topical-overlap check)
#' @keywords internal
.span_content_tokens <- function(x) {
  tok <- strsplit(.span_normalize(x), " ", fixed = TRUE)[[1L]]
  tok <- tok[nchar(tok) >= 4L]
  stop_w <- c(
    "that", "this", "with", "from", "which", "gene", "genes", "protein",
    "involved", "encodes", "encoded", "putative", "annotated", "annotation"
  )
  unique(tok[!tok %in% stop_w])
}

#' Match a quoted string to a candidate span
#'
#' @param quote Verbatim quote claimed to come from a span.
#' @param spans Character vector from [splitEvidenceSpans()].
#' @param span_id Optional declared span ID (e.g. \code{"S2"}); tried first.
#' @param min_chars Minimum normalized quote length (guards trivial quotes).
#' @return list(matched, span_id, span_text, id_corrected, reason)
#' @keywords internal
.span_match_quote <- function(quote, spans, span_id = NULL, min_chars = 4L) {
  spans <- as.character(spans %||% character())
  miss <- function(reason) {
    list(
      matched = FALSE, span_id = NA_character_, span_text = NA_character_,
      id_corrected = FALSE, reason = reason
    )
  }
  if (!length(spans)) {
    return(miss("no_span"))
  }
  nq <- .span_normalize(as.character(quote %||% "")[1L])
  if (!nzchar(nq)) {
    return(miss("no_quote"))
  }
  if (nchar(nq) < min_chars) {
    return(miss("quote_too_short"))
  }
  ids <- .span_ids(spans)
  nspan <- .span_normalize(spans)
  has <- vapply(nspan, function(s) grepl(nq, s, fixed = TRUE), logical(1L))
  if (!any(has)) {
    return(miss("quote_not_in_text"))
  }
  decl <- as.character(span_id %||% NA_character_)[1L]
  if (!is.na(decl) && decl %in% ids && has[match(decl, ids)]) {
    k <- match(decl, ids)
    corrected <- FALSE
  } else {
    k <- which(has)[1L]
    corrected <- !is.na(decl) && nzchar(decl) && !identical(decl, ids[k])
  }
  list(
    matched = TRUE, span_id = ids[k], span_text = spans[k],
    id_corrected = corrected, reason = NULL
  )
}

#' Parse structured claims from an E1 JSON response
#'
#' @param raw JSON string (or already parsed list).
#' @return \code{NULL} when the \code{claims} key is absent / JSON invalid;
#'   otherwise a (possibly empty) list of list(claim, quote, span_id).
#' @keywords internal
.span_parse_claims <- function(raw) {
  parsed <- if (is.list(raw)) {
    raw
  } else {
    tryCatch(
      jsonlite::fromJSON(as.character(raw)[1L], simplifyVector = FALSE),
      error = function(e) NULL
    )
  }
  if (is.null(parsed) || !is.list(parsed) || !"claims" %in% names(parsed)) {
    return(NULL)
  }
  rows <- parsed$claims
  if (!is.list(rows)) {
    return(list())
  }
  out <- list()
  for (row in rows) {
    if (is.character(row)) {
      row <- list(claim = row[1L])
    }
    if (!is.list(row)) {
      next
    }
    out[[length(out) + 1L]] <- list(
      claim = as.character(row$claim %||% row$text %||% "")[1L],
      quote = as.character(row$quote %||% row$span_text %||% "")[1L],
      span_id = as.character(row$span_id %||% NA_character_)[1L]
    )
  }
  out
}

#' Ground structured claims to candidate spans
#'
#' Keeps claims whose \code{quote} exists in a span and whose claim text shares
#' at least one content token with that span; discards the rest.
#'
#' @param claims List of list(claim, quote, span_id) (see [.span_parse_claims()]).
#' @param spans Character vector from [splitEvidenceSpans()].
#' @param allow_numbers Optional numeric allowlist; claims with other numbers
#'   are discarded (\code{ungrounded_number}).
#' @param min_chars Passed to [.span_match_quote()].
#' @return list(kept, discarded, n_claims, n_kept, n_discarded, span_match_rate,
#'   status, n_spans). \code{status} is one of \code{no_span}, \code{no_claims},
#'   \code{ungrounded}, \code{partial}, \code{grounded}.
#' @keywords internal
.span_ground_claims <- function(claims, spans, allow_numbers = NULL,
                                min_chars = 4L) {
  spans <- as.character(spans %||% character())
  kept <- list()
  discarded <- list()
  for (cl in claims %||% list()) {
    claim <- as.character(cl$claim %||% "")[1L]
    m <- .span_match_quote(cl$quote, spans, span_id = cl$span_id, min_chars = min_chars)
    reason <- m$reason
    if (isTRUE(m$matched)) {
      ctoks <- .span_content_tokens(claim)
      stoks <- .span_content_tokens(m$span_text)
      if (!nzchar(trimws(claim))) {
        reason <- "empty_claim"
      } else if (length(ctoks) && !any(ctoks %in% stoks)) {
        reason <- "no_token_overlap"
      } else if (!is.null(allow_numbers)) {
        found <- .e_extract_numbers(claim)
        if (length(found) && !all(.e_numbers_allowed(found, allow_numbers))) {
          reason <- "ungrounded_number"
        }
      }
    }
    if (is.null(reason)) {
      kept[[length(kept) + 1L]] <- list(
        claim = claim, quote = as.character(cl$quote)[1L],
        span_id = m$span_id, span_text = m$span_text
      )
    } else {
      discarded[[length(discarded) + 1L]] <- list(
        claim = claim, quote = as.character(cl$quote %||% "")[1L],
        span_id = as.character(cl$span_id %||% NA_character_)[1L],
        reason = reason
      )
    }
  }
  n_claims <- length(kept) + length(discarded)
  status <- if (!length(spans)) {
    "no_span"
  } else if (!n_claims) {
    "no_claims"
  } else if (!length(kept)) {
    "ungrounded"
  } else if (length(discarded)) {
    "partial"
  } else {
    "grounded"
  }
  list(
    kept = kept,
    discarded = discarded,
    n_claims = n_claims,
    n_kept = length(kept),
    n_discarded = length(discarded),
    span_match_rate = if (n_claims) length(kept) / n_claims else NA_real_,
    status = status,
    n_spans = length(spans)
  )
}

#' Ground plain claim strings (substring of a span); legacy / simple form
#'
#' @param claims Character vector of claim strings (or list with \code{$text}).
#' @param spans Character vector from [splitEvidenceSpans()].
#' @param ignore_case Logical.
#' @return list(kept, discarded, span_hit_rate, zero_hit)
#' @keywords internal
groundClaimsToSpans <- function(claims, spans, ignore_case = TRUE) {
  if (is.list(claims) && length(claims) && is.list(claims[[1L]])) {
    claim_txt <- vapply(
      claims, function(c) as.character(c$text %||% "")[1L], character(1L)
    )
  } else {
    claim_txt <- as.character(claims %||% character())
  }
  spans <- as.character(spans %||% character())
  norm <- function(x) if (ignore_case) tolower(x) else x
  spans_cmp <- norm(spans)
  kept <- character()
  discarded <- character()
  for (cl in claim_txt) {
    if (!nzchar(trimws(cl))) {
      next
    }
    needle <- norm(cl)
    hit <- length(spans_cmp) > 0L && any(vapply(
      spans_cmp, function(sp) grepl(needle, sp, fixed = TRUE), logical(1L)
    ))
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

#' Prose assembled in code from grounded claims (no LLM)
#' @keywords internal
.span_claims_text <- function(kept) {
  txt <- vapply(kept, function(k) trimws(as.character(k$claim)[1L]), character(1L))
  txt <- txt[nzchar(txt)]
  if (!length(txt)) {
    return("")
  }
  txt <- ifelse(grepl("[.!?]$", txt), txt, paste0(txt, "."))
  paste(txt, collapse = " ")
}

#' Text shown when no grounded span supports keyword evidence
#' @keywords internal
.span_ungrounded_text <- function(gene_id, status = "ungrounded") {
  if (identical(status, "no_span")) {
    paste0(
      "Ungrounded (no span): no free-description text available for ",
      as.character(gene_id)[1L], "."
    )
  } else {
    paste0(
      "Ungrounded: no claim matched a span of the free-description text for ",
      as.character(gene_id)[1L], "."
    )
  }
}

#' Per-gene span-grounding metadata (counts only; M1 input)
#' @keywords internal
.span_gene_meta <- function(status, n_spans = 0L, ground = NULL) {
  reasons <- character()
  if (!is.null(ground) && length(ground$discarded)) {
    reasons <- vapply(
      ground$discarded, function(d) as.character(d$reason)[1L], character(1L)
    )
  }
  list(
    status = status,
    n_spans = as.integer(n_spans),
    n_claims = as.integer(ground$n_claims %||% 0L),
    n_kept = as.integer(ground$n_kept %||% 0L),
    n_discarded = as.integer(ground$n_discarded %||% 0L),
    discard_reasons = as.list(table(reasons))
  )
}

#' Aggregate per-gene span metadata into run_metadata (M1)
#'
#' @param metas List of [.span_gene_meta()] (NULL entries ignored).
#' @keywords internal
.span_grounding_aggregate <- function(metas) {
  metas <- Filter(Negate(is.null), metas %||% list())
  n_claims <- sum(vapply(metas, function(m) m$n_claims %||% 0L, integer(1L)))
  n_kept <- sum(vapply(metas, function(m) m$n_kept %||% 0L, integer(1L)))
  status <- vapply(metas, function(m) as.character(m$status %||% "unknown")[1L],
                   character(1L))
  reasons <- unlist(lapply(metas, function(m) {
    r <- m$discard_reasons %||% list()
    rep(names(r), as.integer(unlist(r)))
  }), use.names = FALSE)
  list(
    n_genes = length(metas),
    n_spans = sum(vapply(metas, function(m) m$n_spans %||% 0L, integer(1L))),
    n_claims = as.integer(n_claims),
    n_claims_kept = as.integer(n_kept),
    n_claims_discarded = as.integer(n_claims - n_kept),
    span_match_rate = if (n_claims > 0L) n_kept / n_claims else NA_real_,
    n_genes_no_span = sum(status == "no_span"),
    n_genes_ungrounded = sum(status == "ungrounded"),
    status_counts = as.list(table(status)),
    discard_reasons = as.list(table(as.character(reasons)))
  )
}
