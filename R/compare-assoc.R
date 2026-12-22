################################################################################
#' Compare peak-lead associations across engines
#'
#' Sensitivity analysis for peak leads after [callPeakBlock()] (and optionally
#' [recalcAssoc()]). Retests **lead markers only** with single-marker engines
#' and joins results to the primary scan p-values (from [scanAssoc()] or
#' external tools via [assignPvalues()], e.g. GEMMA).
#'
#' Default engines: GLM, gaston LMM (`mlm`), and optionally rrBLUP (P3D /
#' EMMAX-style scores via \code{rrBLUP::mixed.solve}). Genome-wide kinship is
#' computed once and shared by \code{mlm} and \code{rrBLUP}. Multi-locus
#' methods (FarmCPU, BLINK, MLMM) are intentionally out of scope; use
#' [recalcAssoc()] / [conditionalAssoc()] for conditional peak structure.
#'
#' @param object A \code{LazyGas} object with scan and peakcall results.
#' @param methods Character vector of engines to run. Subset of
#'   \code{c("glm", "mlm", "rrBLUP")}. Missing Suggested packages (rrBLUP)
#'   cause that method to be skipped with a warning.
#' @param source Peak lead source: \code{"recalc"} (preferred when available)
#'   or \code{"peakcall"}.
#' @param phenotypes Phenotype names or indices; \code{NULL} = all phenotypes.
#' @param fixed_effect Optional numeric fixed-effect matrix/data.frame (rows =
#'   samples). When \code{NULL}, scan-stored fixed effects are reused if present.
#' @param n_threads Reserved for future parallelization (currently unused).
#' @param store If \code{TRUE}, write per-phenotype tables to the companion
#'   store under \code{compare/}.
#' @param ... Unused; for S4 generic compatibility.
#'
#' @return A \code{data.frame} with one row per peak lead and columns
#'   \code{pheno}, \code{peak_ID}, \code{variant_ID}, primary scan stats, and
#'   per-method \code{P_*} / \code{Coef_*} / \code{negLog10P_*} columns.
#'   Attributes include \code{methods_run}, \code{methods_skipped},
#'   \code{source}, and \code{kinship}.
#'
#' @seealso [scanAssoc()], [callPeakBlock()], [recalcAssoc()], [assignPvalues()]
#' @export
setGeneric(
  "compareAssoc",
  function(object,
           methods = c("glm", "mlm", "rrBLUP"),
           source = c("recalc", "peakcall"),
           phenotypes = NULL,
           fixed_effect = NULL,
           n_threads = NULL,
           store = TRUE,
           ...) {
    standardGeneric("compareAssoc")
  }
)

#' @rdname compareAssoc
#' @export
setMethod(
  "compareAssoc",
  "LazyGas",
  function(object,
           methods = c("glm", "mlm", "rrBLUP"),
           source = c("recalc", "peakcall"),
           phenotypes = NULL,
           fixed_effect = NULL,
           n_threads = NULL,
           store = TRUE,
           ...) {
    source <- match.arg(source)
    methods <- unique(as.character(methods))
    allowed <- c("glm", "mlm", "rrBLUP")
    bad <- setdiff(methods, allowed)
    if (length(bad) > 0L) {
      stop(
        "Unknown methods: ", paste(bad, collapse = ", "),
        ". Allowed: ", paste(allowed, collapse = ", "),
        call. = FALSE
      )
    }
    if (length(methods) == 0L) {
      stop("methods must contain at least one engine.", call. = FALSE)
    }

    if (!.store_section_exists(object, "peakcall") &&
        !.store_section_exists(object, "scan")) {
      stop(
        "No scan/peakcall data. Run scanAssoc()/assignPvalues() and callPeakBlock().",
        call. = FALSE
      )
    }
    if (!.store_section_exists(object, "peakcall")) {
      stop("No peakcall data. Run callPeakBlock() first.", call. = FALSE)
    }
    if (identical(source, "recalc") && !.store_section_exists(object, "recalc")) {
      warning(
        "source='recalc' requested but recalc data missing; falling back to peakcall.",
        call. = FALSE
      )
      source <- "peakcall"
    }

    methods_plan <- .compare_resolve_methods(methods)
    methods_run <- methods_plan$run
    methods_skipped <- methods_plan$skipped

    pheno_all <- getPheno(object = object)$pheno_names
    if (is.null(phenotypes)) {
      pheno_names <- pheno_all
    } else if (is.numeric(phenotypes) || is.logical(phenotypes)) {
      pheno_names <- pheno_all[phenotypes]
    } else {
      pheno_names <- as.character(phenotypes)
      miss <- setdiff(pheno_names, pheno_all)
      if (length(miss) > 0L) {
        stop("Unknown phenotypes: ", paste(miss, collapse = ", "), call. = FALSE)
      }
    }
    pheno_names <- pheno_names[!is.na(pheno_names) & nzchar(pheno_names)]
    if (length(pheno_names) == 0L) {
      stop("No phenotypes selected.", call. = FALSE)
    }

    fixed_effect <- .compare_resolve_fixed_effect(object, fixed_effect)

    kinship <- NULL
    if (any(methods_run %in% c("mlm", "rrBLUP"))) {
      message("compareAssoc: computing genome-wide kinship (shared by mlm/rrBLUP)...")
      kinship <- .compare_genome_wide_kinship(object = object)
    }

    rows <- lapply(pheno_names, function(pn) {
      message("compareAssoc: ", pn)
      .compare_assoc_one_pheno(
        object = object,
        pheno_name = pn,
        methods_run = methods_run,
        source = source,
        fixed_effect = fixed_effect,
        kinship = kinship,
        store = store
      )
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
      out <- .compare_empty_result(methods_run)
    }
    rownames(out) <- NULL

    attr(out, "methods_run") <- methods_run
    attr(out, "methods_skipped") <- methods_skipped
    attr(out, "source") <- source
    attr(out, "kinship") <- if (is.null(kinship)) NA_character_ else kinship$label
    meta <- tryCatch(.store_read_meta(object), error = function(e) list())
    out$scan_pvalue_type <- if (!is.null(meta$scan_pvalue_type)) {
      as.character(meta$scan_pvalue_type)[[1L]]
    } else {
      "unspecified"
    }
    out
  }
)

.compare_resolve_methods <- function(methods) {
  run <- character()
  skipped <- character()
  for (m in methods) {
    if (identical(m, "rrBLUP") && !requireNamespace("rrBLUP", quietly = TRUE)) {
      warning(
        "Package 'rrBLUP' is not installed; skipping method 'rrBLUP'.",
        call. = FALSE
      )
      skipped <- c(skipped, m)
    } else {
      run <- c(run, m)
    }
  }
  list(run = run, skipped = skipped)
}

.compare_resolve_fixed_effect <- function(object, fixed_effect) {
  if (!is.null(fixed_effect)) {
    mat <- as.matrix(fixed_effect)
    if (!is.numeric(mat)) {
      stop("fixed_effect must be numeric.", call. = FALSE)
    }
    return(mat)
  }
  stored <- .store_read_scan_scalar(object, "fixed_effect")
  if (is.null(stored) || length(stored) == 0L) {
    return(NULL)
  }
  mat <- tryCatch(as.matrix(stored), error = function(e) NULL)
  if (is.null(mat) || length(mat) == 0L) {
    return(NULL)
  }
  n_sam <- length(getSamID(object))
  if (nrow(mat) != n_sam) {
    return(NULL)
  }
  if (!is.numeric(mat) || all(!is.finite(mat))) {
    return(NULL)
  }
  mat
}

.compare_empty_result <- function(methods_run) {
  cols <- c("pheno", "peak_ID", "variant_ID", "Chr", "Pos",
            "P_primary", "Coef_primary", "negLog10P_primary", "n_non_missing")
  for (m in methods_run) {
    cols <- c(cols, paste0("P_", m), paste0("Coef_", m), paste0("negLog10P_", m))
  }
  out <- data.frame(matrix(ncol = length(cols), nrow = 0))
  names(out) <- cols
  out$pheno <- character()
  out$peak_ID <- integer()
  out$variant_ID <- character()
  out
}

.compare_peak_leads <- function(object, pheno_name, source) {
  empty <- data.frame(
    peak_ID = integer(),
    variant_ID = character(),
    stringsAsFactors = FALSE
  )
  use_recalc <- identical(source, "recalc")
  if (use_recalc && !.store_section_exists(object, "recalc")) {
    return(empty)
  }
  if (!use_recalc && !.store_section_exists(object, "peakcall")) {
    return(empty)
  }

  # Companion parquet path (preferred when available).
  if (!.store_is_gds(object)) {
    section <- if (use_recalc) "recalc" else "peakcall"
    peaks <- .store_read_peaks_df(object, section, pheno_name, "peaks")
    if (!is.null(peaks) && nrow(peaks) > 0L &&
        all(c("peak_ID", "peak_variant_ID") %in% names(peaks))) {
      return(data.frame(
        peak_ID = as.integer(peaks$peak_ID),
        variant_ID = as.character(peaks$peak_variant_ID),
        stringsAsFactors = FALSE
      ))
    }
  }

  # GDS / fallback: unique leads from joined peakcall table.
  pk <- .get_peakcall(object = object, pheno_name = pheno_name, recalc = use_recalc)
  if (is.null(pk) || nrow(pk) == 0L) {
    return(empty)
  }
  if (!all(c("peak_ID", "peak_variant_ID") %in% names(pk))) {
    return(empty)
  }
  leads <- unique(pk[, c("peak_ID", "peak_variant_ID"), drop = FALSE])
  data.frame(
    peak_ID = as.integer(leads$peak_ID),
    variant_ID = as.character(leads$peak_variant_ID),
    stringsAsFactors = FALSE
  )
}

.compare_primary_stats <- function(object, pheno_name, variant_ids) {
  scan_df <- tryCatch(
    .get_scan(object = object, pheno_name = pheno_name),
    error = function(e) NULL
  )
  n <- length(variant_ids)
  out <- data.frame(
    variant_ID = as.character(variant_ids),
    Chr = rep(NA_character_, n),
    Pos = rep(NA_real_, n),
    P_primary = rep(NA_real_, n),
    Coef_primary = rep(NA_real_, n),
    negLog10P_primary = rep(NA_real_, n),
    stringsAsFactors = FALSE
  )
  if (is.null(scan_df) || nrow(scan_df) == 0L) {
    return(out)
  }
  scan_df$variant_ID <- as.character(scan_df$variant_ID)
  hit <- match(out$variant_ID, scan_df$variant_ID)
  out$Chr <- as.character(scan_df$Chr[hit])
  out$Pos <- as.numeric(scan_df$Pos[hit])
  if ("P.model" %in% names(scan_df)) {
    out$P_primary <- as.numeric(scan_df$P.model[hit])
  }
  if ("negLog10P" %in% names(scan_df)) {
    out$negLog10P_primary <- as.numeric(scan_df$negLog10P[hit])
  } else {
    out$negLog10P_primary <- -log10(out$P_primary)
  }
  coef_cols <- grep("^Coef\\.", names(scan_df), value = TRUE)
  if (length(coef_cols) > 0L) {
    prefer <- intersect(c("Coef.add", "Coef.dosage"), coef_cols)
    use_col <- if (length(prefer) > 0L) prefer[[1]] else coef_cols[[1]]
    out$Coef_primary <- as.numeric(scan_df[[use_col]][hit])
  }
  out
}

.compare_assoc_one_pheno <- function(object,
                                     pheno_name,
                                     methods_run,
                                     source,
                                     fixed_effect,
                                     kinship,
                                     store) {
  leads <- .compare_peak_leads(object, pheno_name, source)
  if (nrow(leads) == 0L) {
    empty <- .compare_empty_result(methods_run)
    if (isTRUE(store)) {
      .store_write_section_df(object, "compare", "leads", empty, pheno_name)
    }
    return(empty)
  }

  primary <- .compare_primary_stats(object, pheno_name, leads$variant_ID)
  pheno_info <- getPheno(object = object)
  i <- match(pheno_name, pheno_info$pheno_names)
  binary <- isTRUE(pheno_info$pheno_type$binary[i])
  pheno_raw <- pheno_info$pheno[[pheno_name]]
  pheno_scale <- if (isTRUE(binary)) {
    1
  } else {
    stats::sd(pheno_raw, na.rm = TRUE)
  }
  pheno_std <- .standardize(val = pheno_raw, binary = binary)

  base <- data.frame(
    pheno = pheno_name,
    peak_ID = leads$peak_ID,
    variant_ID = leads$variant_ID,
    Chr = primary$Chr,
    Pos = primary$Pos,
    P_primary = primary$P_primary,
    Coef_primary = primary$Coef_primary,
    negLog10P_primary = primary$negLog10P_primary,
    stringsAsFactors = FALSE
  )

  method_frames <- list()
  if ("glm" %in% methods_run) {
    method_frames$glm <- .compare_run_glm(
      object = object,
      variant_ids = leads$variant_ID,
      pheno_std = pheno_std,
      pheno_raw = pheno_raw,
      binary = binary,
      pheno_scale = pheno_scale,
      fixed_effect = fixed_effect
    )
  }
  if ("mlm" %in% methods_run) {
    method_frames$mlm <- .compare_run_mlm(
      object = object,
      variant_ids = leads$variant_ID,
      pheno_std = pheno_std,
      pheno_raw = pheno_raw,
      binary = binary,
      pheno_scale = pheno_scale,
      fixed_effect = fixed_effect,
      kinship = kinship
    )
  }
  if ("rrBLUP" %in% methods_run) {
    method_frames$rrBLUP <- .compare_run_rrblup(
      object = object,
      variant_ids = leads$variant_ID,
      pheno_std = pheno_std,
      pheno_raw = pheno_raw,
      binary = binary,
      pheno_scale = pheno_scale,
      fixed_effect = fixed_effect,
      kinship = kinship
    )
  }

  out <- base
  out$n_non_missing <- NA_integer_
  for (m in names(method_frames)) {
    mf <- method_frames[[m]]
    out[[paste0("P_", m)]] <- mf$P
    out[[paste0("Coef_", m)]] <- mf$Coef
    out[[paste0("negLog10P_", m)]] <- mf$negLog10P
    if (all(is.na(out$n_non_missing))) {
      out$n_non_missing <- as.integer(mf$n_non_missing)
    }
  }

  if (isTRUE(store)) {
    .store_write_section_df(object, "compare", "leads", out, pheno_name)
    .store_update_meta(
      object,
      compare_latest = list(
        methods = methods_run,
        source = source,
        kinship = if (is.null(kinship)) NA_character_ else kinship$label,
        timestamp = as.character(Sys.time())
      )
    )
  }
  out
}

.compare_additive_geno <- function(object, variant_id, geno_format) {
  idx <- .variant_id_to_marker_index(object, variant_id)
  g <- getGenoPerMarker(
    object = object,
    geno_format = geno_format,
    marker_index = idx
  )
  if (identical(geno_format, "dosage")) {
    return(as.numeric(g))
  }
  if (is.matrix(g)) {
    return(as.numeric(colSums(g == 1)))
  }
  as.numeric(g)
}

.compare_run_glm <- function(object,
                             variant_ids,
                             pheno_std,
                             pheno_raw,
                             binary,
                             pheno_scale,
                             fixed_effect) {
  geno_format <- .store_read_scan_scalar(object, "geno_format")
  if (is.null(geno_format) || !nzchar(as.character(geno_format)[1L])) {
    geno_format <- "genotype"
  }
  geno_format <- as.character(geno_format)[1L]
  if (!geno_format %in% c("genotype", "corrected", "dosage", "haplotype")) {
    geno_format <- "genotype"
  }

  formula_txt <- .store_read_scan_scalar(object, "formula")
  if (is.null(formula_txt) || !nzchar(as.character(formula_txt)[1L])) {
    formula_txt <- "add"
  }
  formula_txt <- as.character(formula_txt)[1L]

  conv_fun_txt <- .store_read_scan_scalar(object, "conv_fun")
  conv_fun <- if (!is.null(conv_fun_txt) && any(nzchar(as.character(conv_fun_txt)))) {
    eval(parse(text = paste(as.character(conv_fun_txt), collapse = "\n")))
  } else if (identical(geno_format, "dosage") || identical(formula_txt, "add")) {
    NULL
  } else {
    makeConvFun(geno_format = geno_format, n_levels = 3L)
  }

  family <- if (isTRUE(binary)) "binomial" else "gaussian"
  n <- length(variant_ids)
  P <- rep(NA_real_, n)
  Coef <- rep(NA_real_, n)
  n_ok <- rep(NA_integer_, n)

  for (i in seq_len(n)) {
    g <- .compare_additive_geno(object, variant_ids[[i]], geno_format)
    df <- .makeDF(g = g, phe = pheno_std, conv_fun = conv_fun, formula = formula_txt)
    if (!is.null(fixed_effect)) {
      df$df <- cbind(df$df, fixed_effect)
    }
    keep <- stats::complete.cases(df$df)
    n_ok[i] <- sum(keep)
    if (n_ok[i] < 3L) {
      next
    }
    fit <- try(
      stats::glm(df$fml, data = df$df[keep, , drop = FALSE], family = family),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) {
      next
    }
    sm <- summary(fit)
    coef_nm <- setdiff(rownames(sm$coefficients), "(Intercept)")
    if (length(coef_nm) == 0L) {
      next
    }
    term <- coef_nm[1L]
    P[i] <- sm$coefficients[term, 4L]
    beta <- sm$coefficients[term, 1L]
    if (!isTRUE(binary) && is.finite(pheno_scale) && pheno_scale > 0) {
      beta <- beta * pheno_scale
    }
    Coef[i] <- beta
  }

  data.frame(
    P = P,
    Coef = Coef,
    negLog10P = -log10(P),
    n_non_missing = n_ok,
    stringsAsFactors = FALSE
  )
}

.compare_genome_wide_kinship <- function(object) {
  sample_id <- getSamID(object)
  gen <- tryCatch(getGenotype(object, "raw"), error = function(e) NULL)
  geno_label <- "genotype"
  if (is.null(gen)) {
    gen <- tryCatch(getGenotype(object, "cor"), error = function(e) NULL)
    geno_label <- "corrected"
  }
  if (is.null(gen)) {
    stop(
      "Unable to load genotypes for kinship. compareAssoc mlm/rrBLUP need genotype data.",
      call. = FALSE
    )
  }
  snp_id <- getMarID(object)
  chr <- as.numeric(factor(getChromosome(object)))
  pos <- getPosition(object)
  allele <- getAllele(object)
  fam <- data.frame(
    famid = sample_id,
    id = sample_id,
    father = 0,
    mother = 0,
    sex = 0,
    pheno = 0
  )
  bim <- data.frame(
    chr = chr,
    id = snp_id,
    dist = 0,
    pos = pos,
    A1 = .allele_ref(allele),
    A2 = .allele_alt(allele)
  )
  bed_mat <- gaston::as.bed.matrix(x = gen, fam = fam, bim = bim)
  K <- gaston::GRM(x = bed_mat)
  K <- .compare_make_psd(as.matrix(K))
  list(
    K = K,
    sample_id = as.character(sample_id),
    geno_matrix = gen,
    snp_id = as.character(snp_id),
    chr = chr,
    pos = pos,
    allele = allele,
    label = paste0("gaston_GRM_", geno_label)
  )
}

.compare_make_psd <- function(K, eps = 1e-8) {
  K <- as.matrix(K)
  K <- (K + t(K)) / 2
  eg <- eigen(K, symmetric = TRUE)
  vals <- pmax(eg$values, eps)
  out <- eg$vectors %*% (vals * t(eg$vectors))
  dimnames(out) <- dimnames(K)
  out
}

.compare_lead_geno_matrix <- function(kinship, variant_ids) {
  idx <- match(as.character(variant_ids), as.character(kinship$snp_id))
  if (anyNA(idx)) {
    stop(
      "Lead variant(s) missing from kinship genotype matrix: ",
      paste(variant_ids[is.na(idx)], collapse = ", "),
      call. = FALSE
    )
  }
  kinship$geno_matrix[, idx, drop = FALSE]
}

.compare_run_mlm <- function(object,
                             variant_ids,
                             pheno_std,
                             pheno_raw,
                             binary,
                             pheno_scale,
                             fixed_effect,
                             kinship) {
  n <- length(variant_ids)
  P <- rep(NA_real_, n)
  Coef <- rep(NA_real_, n)
  n_ok <- rep(NA_integer_, n)
  if (isTRUE(binary)) {
    warning("compareAssoc method 'mlm' expects quantitative traits; returning NA.", call. = FALSE)
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }
  if (is.null(kinship)) {
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }

  ok <- !is.na(pheno_std)
  n_ok[] <- sum(ok)
  if (sum(ok) < 3L) {
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }

  gen_leads <- .compare_lead_geno_matrix(kinship, variant_ids)
  sample_id <- kinship$sample_id[ok]
  gen_leads <- gen_leads[ok, , drop = FALSE]
  y <- pheno_std[ok]
  K <- kinship$K[ok, ok, drop = FALSE]

  X <- if (is.null(fixed_effect)) {
    matrix(1, nrow = sum(ok), ncol = 1L)
  } else {
    fe <- as.matrix(fixed_effect)[ok, , drop = FALSE]
    cbind(1, fe)
  }

  fam <- data.frame(
    famid = sample_id,
    id = sample_id,
    father = 0,
    mother = 0,
    sex = 0,
    pheno = y
  )
  allele <- kinship$allele[match(as.character(variant_ids), as.character(kinship$snp_id))]
  bim <- data.frame(
    chr = kinship$chr[match(as.character(variant_ids), as.character(kinship$snp_id))],
    id = as.character(variant_ids),
    dist = 0,
    pos = kinship$pos[match(as.character(variant_ids), as.character(kinship$snp_id))],
    A1 = .allele_ref(allele),
    A2 = .allele_alt(allele)
  )
  bed_mat <- gaston::as.bed.matrix(x = gen_leads, fam = fam, bim = bim)
  fit <- try(
    gaston::association.test(
      x = bed_mat,
      Y = y,
      X = X,
      K = K,
      p = 2,
      eigenK = eigen(K),
      test = "wald",
      method = "lmm",
      response = "quantitative"
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) {
    warning("gaston association.test failed in compareAssoc: ",
            as.character(fit), call. = FALSE)
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }

  P <- as.numeric(fit$p)
  beta <- as.numeric(fit$beta)
  if (is.finite(pheno_scale) && pheno_scale > 0) {
    beta <- beta * pheno_scale
  }
  Coef <- beta
  data.frame(
    P = P,
    Coef = Coef,
    negLog10P = -log10(P),
    n_non_missing = n_ok,
    stringsAsFactors = FALSE
  )
}

.compare_run_rrblup <- function(object,
                                variant_ids,
                                pheno_std,
                                pheno_raw,
                                binary,
                                pheno_scale,
                                fixed_effect,
                                kinship) {
  n <- length(variant_ids)
  P <- rep(NA_real_, n)
  Coef <- rep(NA_real_, n)
  n_ok <- rep(NA_integer_, n)
  if (isTRUE(binary)) {
    warning("compareAssoc method 'rrBLUP' expects quantitative traits; returning NA.", call. = FALSE)
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }
  if (is.null(kinship)) {
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }

  ok <- !is.na(pheno_std)
  n_ok[] <- sum(ok)
  if (sum(ok) < 3L) {
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }

  gen_leads <- .compare_lead_geno_matrix(kinship, variant_ids)
  gen_leads <- gen_leads[ok, , drop = FALSE]
  storage.mode(gen_leads) <- "numeric"
  # rrBLUP / EMMAX-style coding (-1/0/1).
  M <- gen_leads - 1
  y <- pheno_std[ok]
  K <- kinship$K[ok, ok, drop = FALSE]
  rownames(K) <- colnames(K) <- kinship$sample_id[ok]

  X <- if (is.null(fixed_effect)) {
    matrix(1, nrow = sum(ok), ncol = 1L)
  } else {
    cbind(1, as.matrix(fixed_effect)[ok, , drop = FALSE])
  }

  scored <- try(
    .compare_rrblup_p3d(y = y, X = X, M = M, K = K),
    silent = TRUE
  )
  if (inherits(scored, "try-error")) {
    warning("rrBLUP P3D failed in compareAssoc: ", as.character(scored), call. = FALSE)
    return(data.frame(P = P, Coef = Coef, negLog10P = -log10(P), n_non_missing = n_ok))
  }

  P <- scored$P
  beta <- scored$Coef
  if (is.finite(pheno_scale) && pheno_scale > 0) {
    beta <- beta * pheno_scale
  }
  Coef <- beta
  data.frame(
    P = P,
    Coef = Coef,
    negLog10P = -log10(P),
    n_non_missing = n_ok,
    stringsAsFactors = FALSE
  )
}

# P3D / EMMAX-style marker scores (rrBLUP::GWAS internals), safe for 1+ markers.
.compare_rrblup_p3d <- function(y, X, M, K) {
  n <- length(y)
  m <- ncol(M)
  P <- rep(NA_real_, m)
  Coef <- rep(NA_real_, m)
  null <- rrBLUP::mixed.solve(y = y, X = X, K = K, return.Hinv = TRUE)
  Hinv <- null$Hinv
  for (i in seq_len(m)) {
    Mi <- as.numeric(M[, i])
    keep <- which(!is.na(Mi))
    if (length(keep) < (ncol(X) + 2L)) {
      next
    }
    if (length(unique(Mi[keep])) < 2L) {
      next
    }
    X3 <- cbind(X[keep, , drop = FALSE], Mi[keep])
    y2 <- y[keep]
    H2 <- Hinv[keep, keep, drop = FALSE]
    p <- ncol(X3)
    v2 <- length(keep) - p
    if (v2 <= 0) {
      next
    }
    W <- crossprod(X3, H2 %*% X3)
    Winv <- try(solve(W), silent = TRUE)
    if (inherits(Winv, "try-error")) {
      next
    }
    beta <- Winv %*% crossprod(X3, H2 %*% y2)
    resid <- y2 - X3 %*% beta
    s2 <- as.double(crossprod(resid, H2 %*% resid)) / v2
    cov_beta <- s2 * Winv
    fstat <- as.numeric(beta[p]^2 / cov_beta[p, p])
    if (!is.finite(fstat) || fstat < 0) {
      next
    }
    x <- v2 / (v2 + fstat)
    P[i] <- stats::pbeta(x, v2 / 2, 0.5)
    Coef[i] <- as.numeric(beta[p])
  }
  list(P = P, Coef = Coef)
}

#' Map phenotype names between batches
#'
#' @param names Character vector of names in the current batch.
#' @param trait_map Named character vector. Names are external / other-batch
#'   labels and values are the names used in \code{names}.
#' @return Character vector of mapped names.
#' @export
mapTraitNames <- function(names, trait_map = NULL) {
  names <- as.character(names)
  if (is.null(trait_map) || !length(trait_map)) {
    return(names)
  }
  mapped <- unname(trait_map[names])
  ifelse(is.na(mapped) | !nzchar(mapped), names, mapped)
}

#' Overlay Manhattan plots from multiple scans
#'
#' @param scans Named list of scan data frames with \code{chr}, \code{pos},
#'   and a p-value column.
#' @param p_col P-value column name.
#' @param pvalue_type Label describing the p-value kind.
#' @export
plotCompareManhattan <- function(scans, p_col = "P.model", pvalue_type = NULL) {
  if (!length(scans)) {
    stop("scans must be a non-empty list.", call. = FALSE)
  }
  rows <- lapply(names(scans), function(nm) {
    df <- scans[[nm]]
    data.frame(
      scan = nm,
      chr = df$chr %||% df$Chr,
      pos = df$pos %||% df$Pos,
      p = df[[p_col]],
      stringsAsFactors = FALSE
    )
  })
  plot_df <- do.call(rbind, rows)
  plot_df <- plot_df[is.finite(plot_df$p) & plot_df$p > 0, , drop = FALSE]
  ggplot2::ggplot(plot_df, ggplot2::aes(x = pos, y = -log10(p), color = scan)) +
    ggplot2::geom_point(alpha = 0.6, size = 0.7) +
    ggplot2::facet_wrap(~chr, scales = "free_x") +
    ggplot2::labs(
      title = "Compare Manhattan",
      subtitle = if (is.null(pvalue_type)) NULL else paste("p-value:", pvalue_type),
      x = "Position",
      y = "-log10(p)"
    ) +
    ggplot2::theme_bw()
}

#' Overlap peak intervals with FDR <= 0.05
#'
#' @param peaks_a,peaks_b Peak tables with chromosome and start/end columns.
#' @param trait_map Optional name map applied to a \code{pheno} column.
#' @param fdr_col FDR column. Peaks above 0.05 are dropped when the column exists.
#' @export
comparePeakOverlap <- function(peaks_a, peaks_b, trait_map = NULL, fdr_col = "FDR") {
  prep <- function(peaks) {
    if (is.null(peaks) || !nrow(peaks)) {
      return(peaks)
    }
    if ("pheno" %in% names(peaks)) {
      peaks$pheno <- mapTraitNames(peaks$pheno, trait_map)
    }
    if (fdr_col %in% names(peaks)) {
      peaks <- peaks[is.finite(peaks[[fdr_col]]) & peaks[[fdr_col]] <= 0.05, , drop = FALSE]
    }
    peaks
  }
  a <- prep(peaks_a)
  b <- prep(peaks_b)
  empty <- data.frame(
    peak_a = integer(), peak_b = integer(), chr = character(),
    overlap_start = integer(), overlap_end = integer(),
    stringsAsFactors = FALSE
  )
  if (is.null(a) || is.null(b) || !nrow(a) || !nrow(b)) {
    return(empty)
  }
  chr_a <- as.character(a$chr %||% a$Chr %||% a$chromosome)
  chr_b <- as.character(b$chr %||% b$Chr %||% b$chromosome)
  start_a <- as.integer(a$chr_start %||% a$start %||% a$Start)
  end_a <- as.integer(a$chr_end %||% a$end %||% a$End)
  start_b <- as.integer(b$chr_start %||% b$start %||% b$Start)
  end_b <- as.integer(b$chr_end %||% b$end %||% b$End)
  id_a <- a$peak_ID %||% seq_len(nrow(a))
  id_b <- b$peak_ID %||% seq_len(nrow(b))
  rows <- list()
  for (i in seq_len(nrow(a))) {
    for (j in seq_len(nrow(b))) {
      if (!identical(chr_a[[i]], chr_b[[j]])) {
        next
      }
      lo <- max(start_a[[i]], start_b[[j]])
      hi <- min(end_a[[i]], end_b[[j]])
      if (is.finite(lo) && is.finite(hi) && lo <= hi) {
        rows[[length(rows) + 1L]] <- data.frame(
          peak_a = id_a[[i]],
          peak_b = id_b[[j]],
          chr = chr_a[[i]],
          overlap_start = lo,
          overlap_end = hi,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) {
    return(empty)
  }
  do.call(rbind, rows)
}
