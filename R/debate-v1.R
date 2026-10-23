################################################################################
# Peak debate v1 (idea 7): recommend -> critique -> judge.
# Input is each candidate's Integrated interpretation, not scores or claims.

#' Interpretation text for one Gene_ID
#' @keywords internal
.debate_interpretation_text <- function(gene_id, interpretations) {
  gene_id <- as.character(gene_id)[1L]
  if (is.null(interpretations) || !nzchar(gene_id)) {
    return("")
  }
  hit <- NULL
  if (is.data.frame(interpretations) &&
      all(c("Gene_ID", "interpretation") %in% names(interpretations))) {
    rows <- interpretations[
      as.character(interpretations$Gene_ID) == gene_id, ,
      drop = FALSE
    ]
    if (nrow(rows)) {
      hit <- rows$interpretation[[1L]]
    }
  } else if (is.list(interpretations) || is.character(interpretations)) {
    if (!is.null(names(interpretations)) && gene_id %in% names(interpretations)) {
      hit <- interpretations[[gene_id]]
    }
  }
  if (is.null(hit) || !length(hit)) {
    return("")
  }
  as.character(hit)[1L]
}

#' One candidate as a debate record (Gene_ID and interpretation only)
#' @keywords internal
.debate_candidate_record <- function(row, interpretations) {
  gid <- as.character(row$Gene_ID[1L])
  list(
    Gene_ID = gid,
    interpretation = .debate_interpretation_text(gid, interpretations)
  )
}

#' Build a peak debate packet for the supplied candidate rows
#'
#' \code{llm_report()} passes the Candidate list (composite \code{top_n}).
#' Every supplied row is a comparison candidate. The model sees each gene's
#' Integrated interpretation and no scores, claims, or separate Plausibility
#' field. \code{A} and \code{B} repeat the first two rows for earlier callers
#' and are not sent in the prompt.
#'
#' @param rank_peak Ranked candidates for one peak. Row order follows
#'   \code{rank_within_peak} when that column exists. Rank and score columns
#'   are not copied into the prompt.
#' @param reinterpret_peak Ignored. Hypothesis-card fields are not debate inputs.
#' @param claim_table Ignored. Claim rows are not debate inputs.
#' @param interpretations Named character vector or list of Integrated
#'   interpretation text, keyed by \code{Gene_ID}. A data frame with
#'   \code{Gene_ID} and \code{interpretation} is also accepted. Genes with no
#'   entry are sent with an empty interpretation.
#' @return List with candidates, code_facts, and prompt payloads.
#' @export
buildPeakDebateV1 <- function(rank_peak,
                              reinterpret_peak = NULL,
                              claim_table = NULL,
                              interpretations = NULL) {
  if (is.null(rank_peak) || !nrow(rank_peak)) {
    return(list(ok = FALSE, error = "empty_peak"))
  }
  rp <- rank_peak
  if (!"rank_within_peak" %in% names(rp) && "composite_score" %in% names(rp)) {
    rp <- rp[order(-rp$composite_score, rp$Gene_ID), , drop = FALSE]
    rp$rank_within_peak <- seq_len(nrow(rp))
  }
  rp <- rp[order(rp$rank_within_peak, rp$Gene_ID), , drop = FALSE]
  rp <- rp[!is.na(rp$Gene_ID) & nzchar(as.character(rp$Gene_ID)), , drop = FALSE]
  if (!nrow(rp)) {
    return(list(ok = FALSE, error = "empty_peak"))
  }
  rp <- rp[!duplicated(as.character(rp$Gene_ID)), , drop = FALSE]
  # Accepted so earlier callers still pass. Not copied into the prompt.
  force(reinterpret_peak)
  force(claim_table)
  candidates <- lapply(seq_len(nrow(rp)), function(i) {
    .debate_candidate_record(rp[i, , drop = FALSE], interpretations)
  })

  code_facts <- list(
    candidates = candidates,
    A = candidates[[1L]],
    B = if (length(candidates) >= 2L) candidates[[2L]] else NULL
  )

  list(
    ok = TRUE,
    code_facts = code_facts,
    recommend_prompt = .debate_prompt("recommend", code_facts),
    critique_prompt = .debate_prompt("critique", code_facts),
    judge_prompt = .debate_prompt("judge", code_facts)
  )
}

#' @keywords internal
.debate_prompt <- function(role, code_facts) {
  sys <- paste(
    "You participate in a short peak-level candidate debate.",
    "Each candidate has only a Gene_ID and that gene's Integrated",
    "interpretation. Use only those interpretations.",
    "Do not invent genes, evidence, tissues, pathways, traits, or numbers",
    "that are absent from them.",
    "Do not prefer a gene because its interpretation is written more",
    "assertively. Weigh the evidence each interpretation cites, and where",
    "that evidence agrees or is thin.",
    "A Plausibility line inside an interpretation is part of that paragraph.",
    "It is not a separate score.",
    "Name only Gene_IDs from the candidate list.",
    "The genes you name are priority candidates for this peak.",
    "They are not a determination of the causal gene.",
    "Return JSON: {\"text\": \"...\"}."
  )
  task <- switch(
    role,
    recommend = paste(
      "Compare the Integrated interpretations.",
      "Choose the most plausible gene or genes (one or more) and give the",
      "reasons. Base the choice on the evidence those interpretations cite,",
      "not on how firmly they are phrased."
    ),
    critique = paste(
      "Respond to Recommend. Where Recommend's reasons contain a",
      "contradiction or a weak point, state that counterargument.",
      "If no material counterargument holds, say so and do not invent one.",
      "If another gene on the list could also be a candidate, give the",
      "reason from that gene's interpretation."
    ),
    judge = paste(
      "Read Recommend and Critique.",
      "Decide which opinion is better supported, or that they are too close",
      "to call. Then name the higher-priority gene or genes (one or more).",
      "These are priority candidates, not a determination of the causal gene.",
      "Weigh the evidence cited in the interpretations, not how firmly",
      "either side is phrased."
    ),
    "Comment briefly."
  )
  shown <- list(candidates = code_facts$candidates)
  list(
    system = sys,
    user = paste0(
      "Role: ", role, "\nTask: ", task, "\ninterpretations:\n",
      jsonlite::toJSON(shown, auto_unbox = TRUE, null = "null")
    )
  )
}

#' Run peak debate v1 LLM round-trip (recommend → critique → judge)
#'
#' Requires LLM settings. Calls [llmChat()] three times and checks judge
#' grounding (M10).
#'
#' @param packet Output of [buildPeakDebateV1()].
#' @param llm List with \code{model}, \code{base_url}, optional \code{timeout}.
#' @return \code{packet} with \code{recommend_text}, \code{critique_text},
#'   \code{judge_text}, \code{grounding}, \code{llm_ran}, \code{llm_calls}.
#' @export
runPeakDebateV1 <- function(packet, llm) {
  if (is.null(packet) || !isTRUE(packet$ok)) {
    return(packet)
  }
  if (is.null(llm) || is.null(llm$model)) {
    stop(
      "runPeakDebateV1 requires llm settings (model / base_url). ",
      "Non-LLM analysis ends at listCandidate().",
      call. = FALSE
    )
  }

  extract_text <- function(raw) {
    if (inherits(raw, "error") || is.null(raw)) {
      return(NA_character_)
    }
    parsed <- tryCatch(
      jsonlite::fromJSON(as.character(raw)[1L], simplifyVector = FALSE),
      error = function(e) NULL
    )
    if (is.null(parsed)) {
      return(as.character(raw)[1L])
    }
    as.character(parsed$text %||% parsed$interpretation %||% raw)[1L]
  }

  call_role <- function(prompt, extra_user = NULL) {
    user <- prompt$user
    if (!is.null(extra_user) && nzchar(as.character(extra_user)[1L])) {
      user <- paste0(user, "\n\n", as.character(extra_user)[1L])
    }
    tryCatch(
      llmChat(
        messages = list(
          list(role = "system", content = prompt$system),
          list(role = "user", content = user)
        ),
        model = llm$model,
        base_url = llm$base_url,
        json_mode = TRUE,
        timeout = llm$timeout %||% 600
      ),
      error = function(e) e
    )
  }

  n_calls <- 0L
  rec_raw <- call_role(packet$recommend_prompt)
  n_calls <- n_calls + 1L
  rec_txt <- extract_text(rec_raw)
  if (inherits(rec_raw, "error") || is.na(rec_txt) || !nzchar(rec_txt)) {
    stop(
      "debate recommend failed: ",
      if (inherits(rec_raw, "error")) conditionMessage(rec_raw) else "empty",
      call. = FALSE
    )
  }
  packet$recommend_text <- rec_txt

  cri_raw <- call_role(
    packet$critique_prompt,
    paste0("Recommend said:\n", rec_txt)
  )
  n_calls <- n_calls + 1L
  cri_txt <- extract_text(cri_raw)
  if (inherits(cri_raw, "error") || is.na(cri_txt) || !nzchar(cri_txt)) {
    stop(
      "debate critique failed: ",
      if (inherits(cri_raw, "error")) conditionMessage(cri_raw) else "empty",
      call. = FALSE
    )
  }
  packet$critique_text <- cri_txt

  jud_raw <- call_role(
    packet$judge_prompt,
    paste0(
      "Recommend said:\n", rec_txt,
      "\n\nCritique said:\n", cri_txt
    )
  )
  n_calls <- n_calls + 1L
  jud_txt <- extract_text(jud_raw)
  if (inherits(jud_raw, "error") || is.na(jud_txt) || !nzchar(jud_txt)) {
    stop(
      "debate judge failed: ",
      if (inherits(jud_raw, "error")) conditionMessage(jud_raw) else "empty",
      call. = FALSE
    )
  }
  packet$judge_text <- jud_txt
  packet$grounding <- debateJudgeGroundingViolations(
    packet$judge_text, packet$code_facts
  )
  packet$llm_ran <- TRUE
  packet$llm_calls <- as.integer(n_calls)
  packet
}

#' Detect Gene_IDs or numbers in judge text absent from the interpretations
#'
#' Gene_IDs must be on the candidate list. Numbers must appear in a supplied
#' Integrated interpretation (M10).
#' @param text Judge prose.
#' @param code_facts Debate packet \code{code_facts}.
#' @return List with \code{bad_genes}, \code{bad_numbers}, \code{n_violations}.
#' @export
debateJudgeGroundingViolations <- function(text, code_facts) {
  text <- as.character(text %||% "")[1L]
  candidate_ids <- character()
  if (!is.null(code_facts$candidates) && length(code_facts$candidates)) {
    candidate_ids <- vapply(code_facts$candidates, function(rec) {
      as.character(rec$Gene_ID %||% NA_character_)[1L]
    }, character(1L))
  }
  allowed_genes <- unique(na.omit(c(
    candidate_ids,
    code_facts$A$Gene_ID,
    code_facts$B$Gene_ID,
    if (!is.null(code_facts$champions) && is.data.frame(code_facts$champions)) {
      as.character(code_facts$champions$Gene_ID)
    } else {
      character()
    }
  )))
  # RAP-like IDs in text
  found_genes <- unique(unlist(regmatches(
    text,
    gregexpr("Os[0-9]{2}g[0-9]{7}|LOC_Os[0-9]+g[0-9]+|[A-Za-z][A-Za-z0-9_.-]{2,}", text)
  )))
  # keep only gene-like tokens that look like IDs
  found_genes <- found_genes[grepl("^(Os|LOC_Os)", found_genes)]
  bad_genes <- setdiff(found_genes, allowed_genes)

  interp_nums <- unlist(lapply(code_facts$candidates, function(rec) {
    .e_extract_numbers(rec$interpretation %||% "")
  }), use.names = FALSE)
  allowed_nums <- unique(stats::na.omit(c(
    suppressWarnings(as.numeric(unlist(
      list(code_facts$candidates, code_facts$A, code_facts$B)
    ))),
    interp_nums
  )))
  found_nums <- unique(.e_extract_numbers(text))
  bad_nums <- setdiff(found_nums, as.character(allowed_nums))
  # allow integers that appear as ranks already covered; filter empty
  bad_nums <- bad_nums[nzchar(bad_nums)]

  list(
    bad_genes = bad_genes,
    bad_numbers = bad_nums,
    n_violations = length(bad_genes) + length(bad_nums)
  )
}

#' Format debate HTML block
#' @export
formatPeakDebateHtml <- function(debate_result) {
  if (is.null(debate_result) || !isTRUE(debate_result$ok)) {
    return("<p class=\"lazygas-debate\">(no debate)</p>\n")
  }
  esc <- function(z) {
    z <- as.character(z %||% "")
    z <- gsub("&", "&amp;", z, fixed = TRUE)
    z <- gsub("<", "&lt;", z, fixed = TRUE)
    z <- gsub(">", "&gt;", z, fixed = TRUE)
    z
  }
  paste0(
    "<div class=\"lazygas-debate\">\n",
    "<h3>Peak debate (v1)</h3>\n",
    "<h4>Recommend</h4><p>", esc(debate_result$recommend_text), "</p>\n",
    "<h4>Critique</h4><p>", esc(debate_result$critique_text), "</p>\n",
    "<h4>Judge</h4><p>", esc(debate_result$judge_text), "</p>\n",
    if (!is.null(debate_result$grounding) &&
        isTRUE(debate_result$grounding$n_violations > 0)) {
      paste0(
        "<p class=\"lazygas-debate-violation\">Grounding violations: ",
        esc(debate_result$grounding$n_violations), "</p>\n"
      )
    } else {
      "<p class=\"lazygas-debate-ok\">Judge grounding violations: 0</p>\n"
    },
    "</div>\n"
  )
}
