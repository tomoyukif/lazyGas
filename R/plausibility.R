################################################################################
# Code-driven Plausibility labels (idea 9). LLM explains only; does not choose.

.plausibility_labels <- c(
  "insufficient_evidence",
  "weak",
  "plausible",
  "strong_candidate"
)

#' Load Plausibility rule thresholds from YAML
#'
#' @param path Optional path. Default: package \code{inst/config/plausibility.yaml}.
#' @return Named list with \code{version}, \code{thresholds}, \code{default_active_channels}.
#' @export
loadPlausibilityConfig <- function(path = NULL) {
  if (is.null(path) || !nzchar(as.character(path)[1L])) {
    path <- system.file("config", "plausibility.yaml", package = "lazyGas")
    if (!nzchar(path) || !file.exists(path)) {
      path <- file.path("inst", "config", "plausibility.yaml")
    }
  }
  path <- path.expand(as.character(path)[1L])
  if (!file.exists(path)) {
    stop("plausibility.yaml not found: ", path, call. = FALSE)
  }
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required for Plausibility config.", call. = FALSE)
  }
  raw <- yaml::read_yaml(path)
  thr <- raw$thresholds %||% list()
  list(
    version = as.character(raw$version %||% "1")[1L],
    path = path,
    thresholds = list(
      near_gwas_dist = as.numeric(thr$near_gwas_dist %||% 0.7)[1L],
      strong_gwas_peak = as.numeric(thr$strong_gwas_peak %||% 0.7)[1L],
      top_rank_within_peak = as.integer(thr$top_rank_within_peak %||% 5L)[1L],
      annotation_mid = as.numeric(thr$annotation_mid %||% 0.5)[1L],
      channel_eps = as.numeric(thr$channel_eps %||% 1e-8)[1L]
    ),
    default_active_channels = as.character(
      raw$default_active_channels %||% c("snpeff", "gwas_dist", "gwas_peak")
    )
  )
}

#' Assign a Plausibility label from coded ranking scores (no LLM)
#'
#' Does not change \code{composite_score} / \code{rank_within_peak}. When
#' \code{annotation} is not among \code{active_sources}, annotation thresholds
#' are ignored (non-active zeros do not penalize).
#'
#' @param row One candidate row (list or 1-row data.frame) with score_* columns.
#' @param active_sources Character vector of active ranking sources (optional).
#' @param cfg Output of [loadPlausibilityConfig()] (optional; loaded if NULL).
#' @return Character scalar label.
#' @export
assignPlausibilityLabel <- function(row, active_sources = NULL, cfg = NULL) {
  if (is.null(cfg)) {
    cfg <- loadPlausibilityConfig()
  }
  thr <- cfg$thresholds
  if (is.data.frame(row)) {
    if (!nrow(row)) {
      return("insufficient_evidence")
    }
    row <- as.list(row[1L, , drop = FALSE])
  }
  if (is.null(row) || !length(row)) {
    return("insufficient_evidence")
  }

  num <- function(key, default = 0) {
    v <- suppressWarnings(as.numeric(row[[key]] %||% default)[1L])
    if (!is.finite(v)) default else v
  }
  snpeff <- num("score_snpeff")
  gdist <- num("score_gwas_dist")
  if (!is.finite(gdist) || identical(gdist, 0) && !is.null(row$score_gwas)) {
    # legacy single gwas channel
    if (!"score_gwas_dist" %in% names(row) && "score_gwas" %in% names(row)) {
      gdist <- num("score_gwas")
    }
  }
  gpeak <- num("score_gwas_peak")
  sann <- num("score_annotation")
  rank_wp <- suppressWarnings(as.numeric(row$rank_within_peak %||% NA_real_)[1L])

  sources <- active_sources
  if (is.null(sources) || !length(sources)) {
    sources <- cfg$default_active_channels
  }
  sources <- as.character(sources)
  ann_active <- "annotation" %in% sources
  eps <- thr$channel_eps

  channel_vals <- c()
  if ("snpeff" %in% sources) channel_vals <- c(channel_vals, snpeff)
  if ("gwas_dist" %in% sources) channel_vals <- c(channel_vals, gdist)
  if ("gwas_peak" %in% sources) channel_vals <- c(channel_vals, gpeak)
  if (ann_active) channel_vals <- c(channel_vals, sann)
  if ("expression" %in% sources) {
    channel_vals <- c(channel_vals, num("score_expression"))
  }
  if ("finemap" %in% sources) {
    channel_vals <- c(channel_vals, num("score_finemap"))
  }

  if (!length(channel_vals) || all(channel_vals <= eps)) {
    return("insufficient_evidence")
  }

  near <- gdist >= thr$near_gwas_dist
  peak_strong <- gpeak >= thr$strong_gwas_peak
  top <- is.finite(rank_wp) && rank_wp <= thr$top_rank_within_peak
  high <- abs(snpeff - 1) <= eps || snpeff >= 1
  mod_or_better <- snpeff >= 0.5
  ann_mid <- ann_active && sann >= thr$annotation_mid

  # strong_candidate
  if (near && high && (top || peak_strong)) {
    return("strong_candidate")
  }
  # optional finemap reinforcement (same bar as peak_strong)
  if (near && high && "finemap" %in% sources && num("score_finemap") >= thr$strong_gwas_peak) {
    return("strong_candidate")
  }

  # plausible
  if (near && (mod_or_better || ann_mid)) {
    return("plausible")
  }
  if (high && !near) {
    return("plausible")
  }
  if ("expression" %in% sources && num("score_expression") > eps && near) {
    return("plausible")
  }

  "weak"
}

#' Metadata snippet for run_metadata / tests
#' @keywords internal
.plausibility_run_meta <- function(cfg = NULL) {
  if (is.null(cfg)) {
    cfg <- loadPlausibilityConfig()
  }
  list(
    plausibility_rules_version = cfg$version,
    plausibility_config_path = cfg$path,
    plausibility_thresholds = cfg$thresholds
  )
}
