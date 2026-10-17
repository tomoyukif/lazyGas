################################################################################
# Unified evidence quality gate (idea 3 / ADR). Sentence-level; no full template.

#' Split prose into sentences (simple; good enough for gating)
#' @keywords internal
.eqg_split_sentences <- function(text) {
  text <- as.character(text %||% "")[1L]
  if (!nzchar(trimws(text))) {
    return(character())
  }
  parts <- unlist(strsplit(text, "(?<=[.!?。！？])\\s+", perl = TRUE), use.names = FALSE)
  parts <- trimws(parts)
  parts[nzchar(parts)]
}

#' Numeric allowlist check for one sentence
#' @keywords internal
.eqg_ungrounded_numbers <- function(sentence, allow) {
  found <- .e_extract_numbers(sentence)
  if (!length(found)) {
    return(character())
  }
  ok <- .e_numbers_allowed(found, allow)
  unique(found[!ok])
}

#' Lightweight entailment / contradiction heuristic via LLM (optional)
#' @keywords internal
.eqg_nli_flags <- function(llm, sentence, payload_summary, timeout = 60) {
  if (is.null(llm)) {
    return(character())
  }
  sys <- paste(
    "You check whether a sentence invents pathways, genes, or relations",
    "absent from the evidence summary. Reply JSON only:",
    "{\"flag\": \"ok\"|\"nli_contradict\"|\"nli_ungrounded\"}."
  )
  user <- paste0(
    "Evidence summary (JSON):\n",
    payload_summary,
    "\nSentence:\n", sentence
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
      timeout = timeout
    ),
    error = function(e) NULL
  )
  if (is.null(raw)) {
    return(character())
  }
  parsed <- tryCatch(jsonlite::fromJSON(raw, simplifyVector = FALSE), error = function(e) NULL)
  flag <- as.character(parsed$flag %||% "ok")[1L]
  if (identical(flag, "ok") || !nzchar(flag)) {
    return(character())
  }
  flag
}

#' Rewrite one sentence once under allowlist constraints
#' @keywords internal
.eqg_rewrite_sentence <- function(llm, sentence, allow, return_key, timeout = 120) {
  if (is.null(llm)) {
    return(NULL)
  }
  fix_sys <- paste(
    "Edit the sentence only to remove numbers that are not in the allowed list.",
    "A number that is already in the sentence may stay only when it is also in",
    "the allowed list and it still describes the same fact.",
    "Do not insert any allowed number that the sentence does not already contain.",
    "Do not move a number onto a pathway, tissue, process, or gene it does not measure.",
    "If a magnitude cannot be kept, delete it or replace that magnitude with a",
    "category word (high / moderate / low / near / far / one / few / several / many).",
    "Do not use LaTeX, math delimiters, or \\text.",
    "Do not invent pathways or quantities. Return JSON only:",
    paste0("{\"", return_key, "\": \"...\"}.")
  )
  fix_user <- paste0(
    "Allowed numbers: ", jsonlite::toJSON(unique(allow), auto_unbox = TRUE),
    "\nSentence:\n", sentence
  )
  raw <- tryCatch(
    llmChat(
      messages = list(
        list(role = "system", content = fix_sys),
        list(role = "user", content = fix_user)
      ),
      model = llm$model,
      base_url = llm$base_url,
      json_mode = TRUE,
      timeout = timeout
    ),
    error = function(e) NULL
  )
  if (is.null(raw)) {
    return(NULL)
  }
  parsed <- tryCatch(jsonlite::fromJSON(raw, simplifyVector = FALSE), error = function(e) NULL)
  if (is.null(parsed) || is.null(parsed[[return_key]])) {
    return(NULL)
  }
  as.character(parsed[[return_key]])[1L]
}

#' Unified quality gate: numeric + optional NLI; sentence UX from ADR
#'
#' @return list(ok, text, rewritten, needs_review, review_reasons, reason)
#' @keywords internal
.e_quality_gate_check <- function(llm,
                                  text,
                                  allow,
                                  return_key,
                                  payload = NULL,
                                  check_nli = TRUE) {
  sents <- .eqg_split_sentences(text)
  if (!length(sents)) {
    return(list(
      ok = TRUE, text = text, rewritten = FALSE,
      needs_review = FALSE, review_reasons = list(), reason = NULL
    ))
  }
  payload_summary <- tryCatch(
    jsonlite::toJSON(
      .e_coded_qualitative(payload$coded %||% payload %||% list()),
      auto_unbox = TRUE, null = "null"
    ),
    error = function(e) "{}"
  )
  out_sents <- sents
  review <- list()
  rewritten_any <- FALSE
  for (i in seq_along(sents)) {
    reasons <- character()
    bad_nums <- .eqg_ungrounded_numbers(sents[[i]], allow)
    if (length(bad_nums)) {
      reasons <- c(reasons, "ungrounded_number")
    }
    if (isTRUE(check_nli) && !is.null(llm)) {
      nli <- .eqg_nli_flags(llm, sents[[i]], payload_summary)
      reasons <- c(reasons, nli)
    }
    if (!length(reasons)) {
      next
    }
    # one rewrite attempt for this sentence
    new_s <- .eqg_rewrite_sentence(llm, sents[[i]], allow, return_key)
    if (!is.null(new_s) && nzchar(new_s)) {
      rewritten_any <- TRUE
      bad2 <- .eqg_ungrounded_numbers(new_s, allow)
      if (!length(bad2)) {
        out_sents[[i]] <- new_s
        # still flag NLI issues after rewrite
        if ("nli_contradict" %in% reasons || "nli_ungrounded" %in% reasons) {
          review[[length(review) + 1L]] <- list(
            sentence = new_s,
            reasons = intersect(reasons, c("nli_contradict", "nli_ungrounded"))
          )
        }
        next
      }
      out_sents[[i]] <- new_s
      reasons <- unique(c(reasons, "ungrounded_number"))
    }
    review[[length(review) + 1L]] <- list(
      sentence = out_sents[[i]],
      reasons = unique(reasons)
    )
  }
  final_text <- paste(out_sents, collapse = " ")
  needs <- length(review) > 0L
  list(
    ok = !needs,
    text = final_text,
    rewritten = rewritten_any,
    needs_review = needs,
    review_reasons = review,
    reason = if (needs) {
      paste(unique(unlist(lapply(review, `[[`, "reasons"))), collapse = ",")
    } else {
      NULL
    }
  )
}

#' HTML marker for sentences needing review
#' @keywords internal
.eqg_mark_needs_review_html <- function(text, review_reasons) {
  if (!length(review_reasons)) {
    return(as.character(text %||% ""))
  }
  esc <- function(z) {
    z <- as.character(z)
    z <- gsub("&", "&amp;", z, fixed = TRUE)
    z <- gsub("<", "&lt;", z, fixed = TRUE)
    z <- gsub(">", "&gt;", z, fixed = TRUE)
    z
  }
  paste0(
    "<div class=\"lazygas-needs-review\">",
    "<span class=\"lazygas-needs-review-badge\">要確認</span> ",
    esc(text),
    "<ul class=\"lazygas-review-reasons\">",
    paste(
      vapply(review_reasons, function(r) {
        paste0(
          "<li>", esc(paste(r$reasons, collapse = ", ")),
          ": ", esc(r$sentence), "</li>"
        )
      }, character(1L)),
      collapse = ""
    ),
    "</ul></div>"
  )
}
