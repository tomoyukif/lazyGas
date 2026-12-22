# Profile G: gene tests, gene peaks, and member-only candidates.

.resolve_pheno_names <- function(object, pheno = NULL) {
  names <- getPheno(object)$pheno_names
  if (is.null(names) || !length(names)) {
    stop("No phenotype data. Run assignPheno() first.", call. = FALSE)
  }
  if (is.null(pheno)) {
    return(as.character(names))
  }
  if (is.numeric(pheno)) {
    return(as.character(names[pheno]))
  }
  pheno <- as.character(pheno)
  miss <- setdiff(pheno, names)
  if (length(miss)) {
    stop("Unknown phenotype(s): ", paste(miss, collapse = ", "), call. = FALSE)
  }
  pheno
}

.store_done_path <- function(object, section, pheno_name) {
  file.path(
    .store_path(object),
    section,
    paste0("done_", .store_safe_name(pheno_name))
  )
}

.store_mark_done <- function(object, section, pheno_name) {
  if (.store_is_gds(object)) {
    return(invisible(NULL))
  }
  path <- .store_done_path(object, section, pheno_name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  .with_store_lock(object, {
    writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), path)
  })
  invisible(path)
}

.store_is_done <- function(object, section, pheno_name) {
  if (.store_is_gds(object)) {
    return(FALSE)
  }
  if (file.exists(.store_done_path(object, section, pheno_name))) {
    return(TRUE)
  }
  kind <- switch(
    section,
    gene_scan = "genes",
    gene_peak = "peaks",
    gene_candidate = "candidate",
    peakcall = "peaks",
    recalc = "peaks",
    candidate = "candidate",
    NULL
  )
  if (is.null(kind)) {
    return(FALSE)
  }
  file.exists(.store_table_path(object, section, kind, pheno_name))
}

.gene_marker_panel <- function(object,
                               gff,
                               multi_gds_fn = NULL,
                               use_multi = FALSE,
                               missing = 0.2,
                               maf = 0.05) {
  .assert_gds_open(object)
  object <- qcMarkers(
    object,
    missing = missing,
    maf = maf,
    multi_gds_fn = if (isTRUE(use_multi)) multi_gds_fn else NULL
  )
  maps <- .gff_cds_gene_map(gff)
  valid <- .valid_mar(object)
  chr <- .norm_chr(GBScleanR::getChromosome(object, valid = FALSE))
  pos <- as.integer(GBScleanR::getPosition(object, valid = FALSE))
  allele <- as.character(GBScleanR::getAllele(object, valid = FALSE))
  alt <- .allele_alt(allele)
  geno <- GBScleanR::getGenotype(object, "raw", valid = FALSE)
  if (!is.matrix(geno)) {
    geno <- matrix(geno, ncol = 1L)
  }
  cols <- list()
  meta <- list()
  for (j in which(valid & .allele_n(allele) == 2L)) {
    cols[[length(cols) + 1L]] <- geno[, j]
    meta[[length(meta) + 1L]] <- data.frame(
      source = "biallelic",
      marker_index = j,
      chromosome = chr[[j]],
      position = pos[[j]],
      alt = alt[[j]],
      stringsAsFactors = FALSE
    )
  }
  if (isTRUE(use_multi)) {
    if (is.null(multi_gds_fn) || !nzchar(multi_gds_fn) || !file.exists(multi_gds_fn)) {
      stop(
        "Profile G with multi-allelic sites requires the multi-allelic GDS from vcf2gds().",
        call. = FALSE
      )
    }
    multi <- object@lazydata$multi_qc
    if (is.null(multi)) {
      multi <- .multi_site_qc(object, multi_gds_fn, missing = missing, maf = maf)
    }
    for (j in which(multi$keep)) {
      dose <- .multi_alt_dosage(multi$genotype[, , j])
      alts <- multi$alt[[j]]
      for (k in seq_len(ncol(dose))) {
        cols[[length(cols) + 1L]] <- dose[, k]
        meta[[length(meta) + 1L]] <- data.frame(
          source = "multi",
          marker_index = j,
          chromosome = .norm_chr(multi$chromosome[[j]]),
          position = multi$position[[j]],
          alt = if (k <= length(alts)) alts[[k]] else as.character(k),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(cols)) {
    dose <- matrix(numeric(), nrow = nrow(geno), ncol = 0L)
    marker_meta <- data.frame(
      source = character(), marker_index = integer(), chromosome = character(),
      position = integer(), alt = character(), stringsAsFactors = FALSE
    )
  } else {
    dose <- do.call(cbind, cols)
    marker_meta <- do.call(rbind, meta)
  }
  gene_markers <- lapply(maps$genes$gene_id, function(gid) {
    cds <- maps$cds[maps$cds$gene_id == gid, , drop = FALSE]
    which(.markers_in_cds(marker_meta$chromosome, marker_meta$position, cds))
  })
  names(gene_markers) <- maps$genes$gene_id
  list(
    object = object,
    maps = maps,
    dose = dose,
    marker_meta = marker_meta,
    gene_markers = gene_markers
  )
}

.test_one_gene <- function(ix, dose, marker_meta, y, binary, null, pc1, K) {
  empty <- list(
    n_marker = length(ix),
    n_rep = 0L,
    test = NA_character_,
    n_pattern = NA_integer_,
    n_pc = NA_integer_,
    p = NA_real_
  )
  if (!length(ix)) {
    return(empty)
  }
  raw <- dose[, ix, drop = FALSE]
  missing_n <- colSums(is.na(raw))
  imputed <- .impute_dosage(raw)
  reps <- .pick_representatives(
    imputed,
    missing_n = missing_n,
    position = marker_meta$position[ix],
    alt = marker_meta$alt[ix]
  )
  empty$n_rep <- length(reps)
  if (!length(reps)) {
    return(empty)
  }
  rep_mat <- imputed[, reps, drop = FALSE]
  if (is.null(null)) {
    return(empty)
  }
  if (length(reps) <= 40L) {
    hap <- .string_haplotypes(rep_mat)
    if (length(unique(hap[is.finite(y)])) < 2L) {
      empty$test <- "string"
      empty$n_pattern <- length(unique(hap))
      return(empty)
    }
    dummies <- .haplotype_dummies(hap)
    empty$test <- "string"
    empty$n_pattern <- length(unique(hap))
    empty$p <- if (isTRUE(binary)) {
      .binary_score_p(dummies, null)
    } else {
      .p3d_ftest(y, dummies, null, pc1, K)
    }
  } else {
    pcs <- .gene_pcs(rep_mat)
    empty$test <- "pc"
    empty$n_pc <- ncol(pcs)
    if (!ncol(pcs)) {
      return(empty)
    }
    empty$p <- if (isTRUE(binary)) {
      .binary_score_p(pcs, null)
    } else {
      .p3d_ftest(y, pcs, null, pc1, K)
    }
  }
  empty
}

.bh_finite <- function(p) {
  fdr <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  if (any(ok)) {
    fdr[ok] <- stats::p.adjust(p[ok], method = "fdr")
  }
  fdr
}

.write_gene_table <- function(object, section, kind, pheno_name, df) {
  path <- .store_table_path(object, section, kind, pheno_name)
  .store_write_table(object, df, path)
  invisible(path)
}

#' Gene-based association tests for Profile G
#'
#' Tests CDS markers only. Representatives with imputed dosage r^2 >= 0.99 are
#' dropped. Genes with at most 40 representatives use unphased string
#' haplotypes; larger genes use centered principal components.
#'
#' @param object A \code{LazyGas} object.
#' @param gff Gene annotation \code{GRanges}.
#' @param pheno Phenotype names or indices. Default all assigned phenotypes.
#' @param skip_done Skip phenotypes whose gene results are already stored.
#' @param multi_gds_fn Multi-allelic GDS from [vcf2gds()].
#' @param use_multi Include multi-allelic ALT dosage columns.
#' @param missing,maf QC thresholds passed to [qcMarkers()].
#' @export
testGeneAssoc <- function(object,
                          gff,
                          pheno = NULL,
                          skip_done = FALSE,
                          multi_gds_fn = NULL,
                          use_multi = FALSE,
                          missing = 0.2,
                          maf = 0.05) {
  if (!inherits(object, "LazyGas")) {
    stop("'object' must be a LazyGas object.", call. = FALSE)
  }
  if (isTRUE(use_multi)) {
    if (is.null(multi_gds_fn) || !nzchar(multi_gds_fn)) {
      multi_gds_fn <- object@lazydata$multi_gds_fn
    }
    if (is.null(multi_gds_fn) || !file.exists(multi_gds_fn)) {
      stop(
        "Profile G with multi-allelic sites requires the multi-allelic GDS from vcf2gds().",
        call. = FALSE
      )
    }
  }
  panel <- .gene_marker_panel(
    object,
    gff = gff,
    multi_gds_fn = multi_gds_fn,
    use_multi = use_multi,
    missing = missing,
    maf = maf
  )
  object <- panel$object
  kin <- .genome_kinship_pc1(object)
  pheno_info <- getPheno(object)
  for (pheno_name in .resolve_pheno_names(object, pheno)) {
    if (isTRUE(skip_done) && .store_is_done(object, "gene_scan", pheno_name)) {
      next
    }
    i <- match(pheno_name, pheno_info$pheno_names)
    binary <- isTRUE(pheno_info$pheno_type$binary[[i]])
    y <- as.numeric(pheno_info$pheno[, pheno_name])
    if (binary) {
      y <- .recode_binary_pheno(y)
    }
    null <- if (binary) {
      .fit_binary_null(y, kin$pc1, kin$K)
    } else {
      .fit_quantitative_null(y, kin$pc1, kin$K)
    }
    rows <- lapply(seq_len(nrow(panel$maps$genes)), function(gi) {
      gid <- panel$maps$genes$gene_id[[gi]]
      tested <- .test_one_gene(
        ix = panel$gene_markers[[gid]],
        dose = panel$dose,
        marker_meta = panel$marker_meta,
        y = y,
        binary = binary,
        null = null,
        pc1 = kin$pc1,
        K = kin$K
      )
      data.frame(
        gene_id = gid,
        chr = panel$maps$genes$chr[[gi]],
        gene_start = panel$maps$genes$gene_start[[gi]],
        n_marker = tested$n_marker,
        n_rep = tested$n_rep,
        test = tested$test,
        n_pattern = tested$n_pattern,
        n_pc = tested$n_pc,
        p = tested$p,
        p_source = "internal_lmm",
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows)
    out$FDR <- .bh_finite(out$p)
    out$negLog10P <- ifelse(is.finite(out$p) & out$p > 0, -log10(out$p), NA_real_)
    .write_gene_table(object, "gene_scan", "genes", pheno_name, out)
    .store_mark_done(object, "gene_scan", pheno_name)
  }
  if (nrow(panel$maps$unmapped)) {
    .store_write_table(
      object,
      panel$maps$unmapped,
      file.path(.store_path(object), "gene_scan", "unmapped_cds.parquet")
    )
  }
  meta <- .store_read_meta(object)
  meta$profile <- "G"
  meta$gene_p_source <- "internal_lmm"
  .store_write_meta(object, meta)
  invisible(object)
}

.max_gene_r2 <- function(ix_a, ix_b, dose) {
  if (!length(ix_a) || !length(ix_b)) {
    return(0)
  }
  a <- .impute_dosage(dose[, ix_a, drop = FALSE])
  b <- .impute_dosage(dose[, ix_b, drop = FALSE])
  keep_a <- apply(a, 2L, function(z) stats::sd(z) > 0)
  keep_b <- apply(b, 2L, function(z) stats::sd(z) > 0)
  if (!any(keep_a) || !any(keep_b)) {
    return(0)
  }
  r <- stats::cor(a[, keep_a, drop = FALSE], b[, keep_b, drop = FALSE])
  max(r^2, na.rm = TRUE)
}

#' Call Profile G peaks from gene FDR
#'
#' Uses genes with Gene-FDR <= \code{alpha}. Gene-gene LD is the maximum
#' imputed dosage r^2 among all QC-passed CDS markers on the same chromosome.
#'
#' @param object A \code{LazyGas} object with gene scan results.
#' @param gff Gene annotation.
#' @param alpha Gene-FDR threshold.
#' @param threshold Maximum r^2 required to join a lead peak.
#' @param limit_peakcall Maximum peaks per phenotype. Default \code{Inf}.
#' @param pheno,skip_done Resume controls.
#' @param multi_gds_fn,use_multi,missing,maf Marker panel controls.
#' @export
callGenePeak <- function(object,
                         gff,
                         alpha = 0.05,
                         threshold = 0.8,
                         limit_peakcall = Inf,
                         pheno = NULL,
                         skip_done = FALSE,
                         multi_gds_fn = NULL,
                         use_multi = FALSE,
                         missing = 0.2,
                         maf = 0.05) {
  .assert_gds_open(object)
  panel <- .gene_marker_panel(
    object, gff, multi_gds_fn, use_multi, missing, maf
  )
  object <- panel$object
  for (pheno_name in .resolve_pheno_names(object, pheno)) {
    if (isTRUE(skip_done) && .store_is_done(object, "gene_peak", pheno_name)) {
      next
    }
    genes <- .store_read_table(
      object,
      .store_table_path(object, "gene_scan", "genes", pheno_name)
    )
    if (is.null(genes)) {
      stop("No gene scan for ", pheno_name, ". Run testGeneAssoc() or assignPvalues(unit = \"gene\").",
           call. = FALSE)
    }
    pass <- genes[is.finite(genes$FDR) & genes$FDR <= alpha, , drop = FALSE]
    pass <- pass[order(pass$FDR, pass$p, pass$gene_id), , drop = FALSE]
    assigned <- character()
    peak_rows <- list()
    member_rows <- list()
    peak_id <- 0L
    for (lead in pass$gene_id) {
      if (lead %in% assigned) {
        next
      }
      if (peak_id >= limit_peakcall) {
        break
      }
      peak_id <- peak_id + 1L
      lead_chr <- genes$chr[match(lead, genes$gene_id)]
      members <- lead
      candidates <- setdiff(pass$gene_id, assigned)
      for (gid in candidates) {
        if (identical(gid, lead)) {
          next
        }
        if (!identical(genes$chr[match(gid, genes$gene_id)], lead_chr)) {
          next
        }
        r2 <- .max_gene_r2(
          panel$gene_markers[[lead]],
          panel$gene_markers[[gid]],
          panel$dose
        )
        if (is.finite(r2) && r2 >= threshold) {
          members <- c(members, gid)
        }
      }
      assigned <- c(assigned, members)
      peak_rows[[peak_id]] <- data.frame(
        peak_ID = peak_id,
        lead_gene = lead,
        chr = lead_chr,
        n_member = length(members),
        stringsAsFactors = FALSE
      )
      member_rows[[peak_id]] <- data.frame(
        peak_ID = peak_id,
        gene_id = members,
        lead_gene = lead,
        stringsAsFactors = FALSE
      )
    }
    peaks <- if (length(peak_rows)) do.call(rbind, peak_rows) else {
      data.frame(peak_ID = integer(), lead_gene = character(), chr = character(),
                 n_member = integer(), stringsAsFactors = FALSE)
    }
    members <- if (length(member_rows)) do.call(rbind, member_rows) else {
      data.frame(peak_ID = integer(), gene_id = character(), lead_gene = character(),
                 stringsAsFactors = FALSE)
    }
    .write_gene_table(object, "gene_peak", "peaks", pheno_name, peaks)
    .write_gene_table(object, "gene_peak", "members", pheno_name, members)
    .store_mark_done(object, "gene_peak", pheno_name)
  }
  invisible(object)
}

#' List Profile G candidate genes
#'
#' Candidates are peak member genes only, ordered by chromosome, GFF gene start,
#' and gene_id.
#'
#' @inheritParams callGenePeak
#' @export
listGeneCandidate <- function(object,
                              gff,
                              pheno = NULL,
                              skip_done = FALSE) {
  maps <- .gff_cds_gene_map(gff)
  for (pheno_name in .resolve_pheno_names(object, pheno)) {
    if (isTRUE(skip_done) && .store_is_done(object, "gene_candidate", pheno_name)) {
      next
    }
    members <- .store_read_table(
      object,
      .store_table_path(object, "gene_peak", "members", pheno_name)
    )
    genes <- .store_read_table(
      object,
      .store_table_path(object, "gene_scan", "genes", pheno_name)
    )
    if (is.null(members) || !nrow(members)) {
      out <- data.frame(
        peak_ID = integer(), gene_id = character(), lead_gene = character(),
        chr = character(), gene_start = integer(), p = numeric(), FDR = numeric(),
        n_marker = integer(), n_rep = integer(), test = character(),
        p_source = character(), stringsAsFactors = FALSE
      )
    } else {
      idx <- match(members$gene_id, genes$gene_id)
      gidx <- match(members$gene_id, maps$genes$gene_id)
      out <- data.frame(
        peak_ID = members$peak_ID,
        gene_id = members$gene_id,
        lead_gene = members$lead_gene,
        chr = maps$genes$chr[gidx],
        gene_start = maps$genes$gene_start[gidx],
        p = genes$p[idx],
        FDR = genes$FDR[idx],
        n_marker = genes$n_marker[idx],
        n_rep = genes$n_rep[idx],
        test = genes$test[idx],
        p_source = genes$p_source[idx],
        stringsAsFactors = FALSE
      )
      out <- out[order(out$chr, out$gene_start, out$gene_id), , drop = FALSE]
    }
    .write_gene_table(object, "gene_candidate", "candidate", pheno_name, out)
    .store_mark_done(object, "gene_candidate", pheno_name)
  }
  invisible(object)
}

.assign_gene_pvalues <- function(object, pheno_name, p_values, gff) {
  if (is.null(gff)) {
    stop("Gene-unit assignPvalues() requires gff.", call. = FALSE)
  }
  if (!is.data.frame(p_values) || !all(c("gene_id", "p") %in% names(p_values))) {
    stop("Gene-unit p_values must be a data.frame with gene_id and p.", call. = FALSE)
  }
  maps <- .gff_cds_gene_map(gff)
  gene_ids <- as.character(maps$genes$gene_id)
  input_ids <- as.character(p_values$gene_id)
  if (any(!input_ids %in% gene_ids)) {
    stop(
      "Gene IDs absent from the GFF: ",
      paste(unique(input_ids[!input_ids %in% gene_ids]), collapse = ", "),
      call. = FALSE
    )
  }
  if (any(!gene_ids %in% input_ids)) {
    stop(
      "GFF genes missing a p-value: ",
      paste(gene_ids[!gene_ids %in% input_ids], collapse = ", "),
      call. = FALSE
    )
  }
  if (any(duplicated(input_ids))) {
    stop("Gene-unit p_values contain duplicate gene_id values.", call. = FALSE)
  }
  pheno_names <- as.character(pheno_name)
  for (pn in pheno_names) {
    p <- as.numeric(p_values$p[match(gene_ids, input_ids)])
    out <- data.frame(
      gene_id = gene_ids,
      chr = maps$genes$chr,
      gene_start = maps$genes$gene_start,
      n_marker = NA_integer_,
      n_rep = NA_integer_,
      test = NA_character_,
      n_pattern = NA_integer_,
      n_pc = NA_integer_,
      p = p,
      FDR = .bh_finite(p),
      negLog10P = ifelse(is.finite(p) & p > 0, -log10(p), NA_real_),
      p_source = "assignPvalues",
      stringsAsFactors = FALSE
    )
    .write_gene_table(object, "gene_scan", "genes", pn, out)
    .store_mark_done(object, "gene_scan", pn)
  }
  meta <- .store_read_meta(object)
  meta$profile <- "G"
  meta$gene_p_source <- "assignPvalues"
  .store_write_meta(object, meta)
  invisible(object)
}
