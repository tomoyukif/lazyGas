#!/usr/bin/env Rscript
# Phase 0 baseline for agentic capability upgrade.
# Captures current-agentic HTML + metadata for the fixed peak set (use_llm=FALSE
# when no local LLM server is available; records M16 llm_call counts).

suppressPackageStartupMessages({
  if (requireNamespace("devtools", quietly = TRUE)) {
    devtools::load_all("/home/ftom/01_wd/softDevel/lazyGas", quiet = TRUE)
  } else {
    library(lazyGas)
  }
  library(GBScleanR)
})

pkg_root <- "/home/ftom/01_wd/softDevel/lazyGas"
proj_root <- "/home/ftom/01_wd/ai_assited_genetics"
data_dir <- file.path(proj_root, "demo/demo_data/wrcjrc_gwas_2020")
store_wd <- file.path(proj_root, "demo/stores/wrcjrc_gwas_masked")
out_root <- file.path(pkg_root, "run/2026-10-15")
base_dir <- file.path(out_root, "baseline")
dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)

ann_masked <- file.path(
  data_dir,
  "nb_combined_summarized_annotation.masked_HESO1_NAL1.tsv"
)
stopifnot(file.exists(ann_masked), dir.exists(store_wd))

Sys.setenv(
  LAZYGAS_PHASE1_GENOTYPE_GDS = file.path(data_dir, "jrc_wrc_wgs_on_nb_genome.gds"),
  LAZYGAS_PHASE1_SNPEFF_GDS = file.path(data_dir, "jrc_wrc_wgs_on_nb_genome.snpeff.gds"),
  LAZYGAS_PHASE1_GFF = file.path(data_dir, "nb_combined_all_annotated.gff"),
  LAZYGAS_PHASE1_ANN = ann_masked
)

# Fixed peak set (lead-max + gold + extras)
peak_plan <- list(
  list(pheno = "Amylose content", peak_ids = c(1L, 2L, 22L),
       text = "amylose content starch biosynthesis endosperm grain quality",
       tissues = c("seed", "grain", "endosperm")),
  list(pheno = "Leaf width", peak_ids = c(1L, 20L),
       text = "leaf width leaf morphology leaf development lamina",
       tissues = c("leaf", "shoot")),
  list(pheno = "Heading date", peak_ids = c(1L),
       text = "heading date flowering time photoperiod floral transition",
       tissues = c("leaf", "shoot apex", "panicle"))
)

sha <- tryCatch(
  system2("git", c("-C", pkg_root, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)[1],
  error = function(e) NA_character_
)
ver <- as.character(utils::packageVersion("lazyGas"))
use_llm <- isTRUE(as.logical(Sys.getenv("LAZYGAS_BASELINE_USE_LLM", "FALSE")))

message("=== Phase 0 baseline ===")
message("lazyGas=", ver, " sha=", sha, " use_llm=", use_llm)

gds <- file.path(store_wd, "jrc_wrc_wgs_on_nb_genome.gds")
companion <- file.path(store_wd, "jrc_wrc_wgs_on_nb_genome.lazygas")
lg <- buildLazyGas(
  gds_fn = gds,
  load_filter = FALSE,
  companion_path = companion,
  overwrite = FALSE
)
lg <- GBScleanR::resetSamFilter(lg)
lg <- GBScleanR::resetMarFilter(lg)
mask_path <- file.path(store_wd, "phase1_validMar.rds")
if (file.exists(mask_path)) {
  GBScleanR::validMar(lg) <- readRDS(mask_path)
}
lg <- restorePhenoFromStore(lg, warn_stub = FALSE)

gff <- rtracklayer::import.gff(Sys.getenv("LAZYGAS_PHASE1_GFF"))
ann <- utils::read.delim(ann_masked, stringsAsFactors = FALSE, check.names = FALSE)
if (!"Gene_ID" %in% names(ann) && "gene_id" %in% names(ann)) {
  ann$Gene_ID <- ann$gene_id
}

ann_map_path <- file.path(
  proj_root, "demo/run/2026-10-13_masked/ann_column_map.csv"
)
stopifnot(file.exists(ann_map_path))

# Prefer existing ranked tables when present (same corpus as peak_set)
rank_dir <- file.path(proj_root, "demo/run/2026-10-13_masked")

t_wall0 <- proc.time()[["elapsed"]]
report_rows <- list()

for (spec in peak_plan) {
  ph <- spec$pheno
  safe <- gsub("[^A-Za-z0-9]+", "_", ph)
  work_dir <- file.path(base_dir, paste0("work_", safe))
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  writeLazyGasExploreConfig(
    work_dir,
    mapping_mode = "gwas",
    top_n = 10L
  )
  # Seed ann map from masked demo so E path does not need LLM classification
  if (file.exists(ann_map_path)) {
    map_df <- utils::read.csv(ann_map_path, stringsAsFactors = FALSE)
    yaml::write_yaml(
      lapply(seq_len(nrow(map_df)), function(i) as.list(map_df[i, , drop = FALSE])),
      file.path(work_dir, "ann_column_map.yaml")
    )
  }

  rank_csv <- file.path(rank_dir, paste0("rank_", safe, ".csv"))
  rank_result <- if (file.exists(rank_csv)) {
    utils::read.csv(rank_csv, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    NULL
  }

  message("---- llm_report: ", ph, " peaks=", paste(spec$peak_ids, collapse = ","), " ----")
  t0 <- proc.time()[["elapsed"]]
  n_err <- 0L
  rep <- tryCatch(
    llm_report(
      object = lg,
      pheno = ph,
      query = phenotypeQuery(
        text = spec$text,
        tissues = spec$tissues,
        object = lg,
        use_llm = FALSE,
        save = FALSE
      ),
      peak_id = spec$peak_ids,
      rank_result = rank_result,
      use_llm = use_llm,
      query_use_llm = FALSE,
      gff = gff,
      ann = ann,
      work_dir = work_dir,
      sources = c("snpeff", "gwas_dist", "gwas_peak"),
      reinterpret = TRUE,
      download_tenor = FALSE
    ),
    error = function(e) {
      n_err <<- 1L
      message("ERROR ", ph, ": ", conditionMessage(e))
      e
    }
  )
  elapsed <- proc.time()[["elapsed"]] - t0

  html_path <- NA_character_
  meta_path <- file.path(work_dir, "run_metadata.json")
  llm_calls <- NA_integer_
  if (!inherits(rep, "error")) {
    if (is.list(rep) && !is.null(rep$report_path)) {
      html_path <- rep$report_path
    } else if (is.character(rep) && length(rep) == 1L) {
      html_path <- rep
    } else {
      cands <- list.files(work_dir, pattern = "\\.html$", recursive = TRUE, full.names = TRUE)
      if (length(cands)) html_path <- cands[[1L]]
    }
    if (file.exists(meta_path)) {
      meta <- jsonlite::fromJSON(meta_path, simplifyVector = TRUE)
      llm_calls <- if (!is.null(meta$llm_calls)) as.integer(meta$llm_calls) else
        if (!is.null(meta$n_llm_calls)) as.integer(meta$n_llm_calls) else NA_integer_
    }
    # copy HTML next to baseline root for easy browsing
    if (!is.na(html_path) && file.exists(html_path)) {
      dest <- file.path(base_dir, paste0("llm_report_", safe, ".html"))
      file.copy(html_path, dest, overwrite = TRUE)
      html_path <- dest
    }
  }

  report_rows[[length(report_rows) + 1L]] <- data.frame(
    pheno = ph,
    peak_ids = paste(spec$peak_ids, collapse = ","),
    use_llm = use_llm,
    elapsed_sec = elapsed,
    html_path = ifelse(is.na(html_path), NA_character_, html_path),
    work_dir = work_dir,
    error = as.integer(n_err),
    llm_calls = llm_calls,
    stringsAsFactors = FALSE
  )
}

wall <- proc.time()[["elapsed"]] - t_wall0
summary_df <- do.call(rbind, report_rows)
utils::write.csv(summary_df, file.path(base_dir, "baseline_reports.csv"), row.names = FALSE)

# Also keep pointers to interactive summaries from the masked demo (non-LLM ranking UI)
sum_dir <- file.path(base_dir, "interactive_summary_ptrs")
dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)
for (ph in vapply(peak_plan, `[[`, "", "pheno")) {
  safe <- gsub("[^A-Za-z0-9]+", "_", ph)
  src <- file.path(rank_dir, paste0("lazygas_summary_", safe, ".html"))
  if (file.exists(src)) {
    writeLines(normalizePath(src), file.path(sum_dir, paste0(safe, ".path.txt")))
  }
}

baseline_meta <- list(
  phase = "0",
  created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  git_sha = sha,
  lazyGas_version = ver,
  use_llm = use_llm,
  peak_set = file.path(out_root, "agentic_eval/peak_set.md"),
  corpus_rank_dir = rank_dir,
  store_wd = store_wd,
  wall_elapsed_sec = wall,
  m16_note = paste0(
    "llm_calls per phenotype in baseline_reports.csv; ",
    "use_llm=", use_llm, " (set LAZYGAS_BASELINE_USE_LLM=TRUE to re-run with LLM)"
  ),
  m5_note = "Human M5 scoring deferred until HTML reviewed; peak set is fixed.",
  reports = summary_df
)

jsonlite::write_json(
  baseline_meta,
  file.path(base_dir, "baseline_meta.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)

# agentic_eval index
eval_dir <- file.path(out_root, "agentic_eval")
writeLines(
  c(
    "# Phase 0 baseline index",
    "",
    paste0("- baseline dir: `", base_dir, "`"),
    paste0("- meta: `", file.path(base_dir, "baseline_meta.json"), "`"),
    paste0("- reports: `", file.path(base_dir, "baseline_reports.csv"), "`"),
    paste0("- peak_set: `", file.path(eval_dir, "peak_set.md"), "`"),
    paste0("- git_sha: ", sha),
    paste0("- use_llm: ", use_llm)
  ),
  file.path(eval_dir, "README.md")
)

message("=== Phase 0 done ===")
print(summary_df)
try(closeGDS(lg), silent = TRUE)
