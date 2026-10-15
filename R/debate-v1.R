################################################################################
# Peak debate v1 (idea 7): recommend -> critique -> judge; code-grounded.

#' Build a short A vs B debate packet for one peak (no standing agents)
#'
#' @param rank_peak Ranked candidates for one peak.
#' @param reinterpret_peak Optional peak list from PeakReinterpretation.
#' @param claim_table Optional claim triangulation for the peak genes.
#' @return List with candidates, code_facts, and prompt payloads.
#' @export
buildPeakDebateV1 <- function(rank_peak,
                              reinterpret_peak = NULL,
                              claim_table = NULL) {
  if (is.null(rank_peak) || !nrow(rank_peak)) {
    return(list(ok = FALSE, error = "empty_peak"))
  }
  rp <- rank_peak
  if (!"rank_within_peak" %in% names(rp) && "composite_score" %in% names(rp)) {
    rp <- rp[order(-rp$composite_score, rp$Gene_ID), , drop = FALSE]
    rp$rank_within_peak <- seq_len(nrow(rp))
  }
  rp <- rp[order(rp$rank_within_peak, rp$Gene_ID), , drop = FALSE]
  a <- rp[1L, , drop = FALSE]
  b <- if (nrow(rp) >= 2L) rp[2L, , drop = FALSE] else NULL

  code_facts <- list(
    A = list(
      Gene_ID = as.character(a$Gene_ID[1L]),
      rank_within_peak = a$rank_within_peak[1L],
      composite_score = a$composite_score[1L] %||% NA_real_,
      score_snpeff = a$score_snpeff[1L] %||% NA_real_,
      score_gwas_dist = a$score_gwas_dist[1L] %||% NA_real_,
      score_gwas_peak = a$score_gwas_peak[1L] %||% NA_real_,
      score_annotation = a$score_annotation[1L] %||% NA_real_
    ),
    B = if (!is.null(b)) {
      list(
        Gene_ID = as.character(b$Gene_ID[1L]),
        rank_within_peak = b$rank_within_peak[1L],
        composite_score = b$composite_score[1L] %||% NA_real_,
        score_snpeff = b$score_snpeff[1L] %||% NA_real_,
        score_gwas_dist = b$score_gwas_dist[1L] %||% NA_real_,
        score_gwas_peak = b$score_gwas_peak[1L] %||% NA_real_,
        score_annotation = b$score_annotation[1L] %||% NA_real_
      )
    } else {
      NULL
    },
    champions = reinterpret_peak$champions %||% NULL,
    conflicts = reinterpret_peak$conflicts %||% NULL,
    claims = claim_table %||% NULL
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
    "Use ONLY Gene_IDs and numbers present in code_facts JSON.",
    "Do not invent genes, distances, scores, or pathways.",
    "Do not override code Plausibility categories if present.",
    "Return JSON: {\"text\": \"...\"}."
  )
  task <- switch(
    role,
    recommend = "Argue why A is a reasonable prioritization candidate.",
    critique = "Argue limitations of A and why B (if any) matters.",
    judge = paste(
      "Write a short comparison table in prose and a one-sentence conclusion.",
      "Do not declare a unique biological winner."
    ),
    "Comment briefly."
  )
  list(
    system = sys,
    user = paste0(
      "Role: ", role, "\nTask: ", task, "\ncode_facts:\n",
      jsonlite::toJSON(code_facts, auto_unbox = TRUE, null = "null")
    )
  )
}

#' Detect invented Gene_IDs / numbers in judge text (M10)
#' @export
debateJudgeGroundingViolations <- function(text, code_facts) {
  text <- as.character(text %||% "")[1L]
  allowed_genes <- unique(na.omit(c(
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

  allowed_nums <- unique(stats::na.omit(suppressWarnings(
    as.numeric(unlist(code_facts$A))
  )))
  if (!is.null(code_facts$B)) {
    allowed_nums <- unique(c(
      allowed_nums,
      stats::na.omit(suppressWarnings(as.numeric(unlist(code_facts$B))))
    ))
  }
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
