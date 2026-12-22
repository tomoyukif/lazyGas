#' Filter markers by genotype missingness and MAF
#'
#' Missingness and MAF are computed from GT / dosage, not from VCF INFO AN/AF.
#' Defaults are missing <= 0.2 and MAF >= 0.05. Multi-allelic sites are kept or
#' dropped as sites. The update stays in the in-memory \code{validMar()} slot.
#'
#' @param object A \code{LazyGas} object opened on a biallelic GDS.
#' @param missing Maximum missing rate.
#' @param maf Minimum MAF. For a biallelic marker this is the minor-allele
#'   frequency from mean dosage. For a multi-allelic site it is one minus the
#'   frequency of the most common allele.
#' @param multi_gds_fn Optional multi-allelic GDS written by [vcf2gds()].
#' @return The object, invisibly. Multi-allelic keep flags are stored on the object.
#' @export
qcMarkers <- function(object,
                      missing = 0.2,
                      maf = 0.05,
                      multi_gds_fn = NULL) {
  if (!inherits(object, "LazyGas")) {
    stop("'object' must be a LazyGas object.", call. = FALSE)
  }
  .assert_gds_open(object)
  stats <- .biallelic_gt_qc_stats(object)
  keep <- is.finite(stats$missing) & stats$missing <= missing &
    is.finite(stats$maf) & stats$maf >= maf
  allele_n <- .allele_n(GBScleanR::getAllele(object, valid = FALSE))
  keep <- keep & allele_n == 2L
  cur <- .valid_mar(object)
  if (length(keep) != length(cur)) {
    stop("Genotype columns do not match the marker count.", call. = FALSE)
  }
  GBScleanR::validMar(object) <- cur & keep
  object@lazydata$qc_missing <- missing
  object@lazydata$qc_maf <- maf

  if (is.null(multi_gds_fn) || !nzchar(multi_gds_fn)) {
    multi_gds_fn <- object@lazydata$multi_gds_fn
  }
  if (!is.null(multi_gds_fn) && nzchar(multi_gds_fn)) {
    if (!file.exists(multi_gds_fn)) {
      stop("Multi-allelic GDS not found: ", multi_gds_fn, call. = FALSE)
    }
    multi <- .multi_site_qc(object, multi_gds_fn, missing = missing, maf = maf)
    object@lazydata$multi_qc <- multi
    object@lazydata$multi_gds_fn <- normalizePath(multi_gds_fn, winslash = "/", mustWork = TRUE)
  }
  invisible(object)
}

.gds_has_seqarray_genotype <- function(object) {
  nodes <- tryCatch(
    gdsfmt::ls.gdsn(object, recursive = TRUE),
    error = function(e) character()
  )
  "genotype/@data" %in% nodes
}

.qc_from_dosage_matrix <- function(geno) {
  geno <- as.matrix(geno)
  n_mar <- ncol(geno)
  miss <- rep(NA_real_, n_mar)
  maf <- rep(NA_real_, n_mar)
  for (j in seq_len(n_mar)) {
    dose <- geno[, j]
    observed <- is.finite(dose) & dose >= 0 & dose <= 2
    miss[[j]] <- 1 - mean(observed)
    if (!any(observed)) {
      maf[[j]] <- 0
    } else {
      freq <- mean(dose[observed]) / 2
      maf[[j]] <- min(freq, 1 - freq)
    }
  }
  list(missing = miss, maf = maf)
}

.biallelic_gt_qc_stats <- function(object, block = 4000L) {
  n_mar <- length(GBScleanR::getMarID(object, valid = FALSE))
  n_sam <- length(GBScleanR::getSamID(object))
  miss <- rep(NA_real_, n_mar)
  maf <- rep(NA_real_, n_mar)
  if (!n_mar || !n_sam) {
    return(list(missing = miss, maf = maf))
  }
  if (!.gds_has_seqarray_genotype(object)) {
    geno <- GBScleanR::getGenotype(object, node = "raw", valid = FALSE)
    return(.qc_from_dosage_matrix(geno))
  }
  old <- SeqArray::seqGetFilter(object)
  on.exit({
    SeqArray::seqSetFilter(
      object,
      sample.sel = old$sample.sel,
      variant.sel = old$variant.sel,
      verbose = FALSE
    )
  }, add = TRUE)
  for (start in seq.int(1L, n_mar, by = block)) {
    idx <- start:min(n_mar, start + block - 1L)
    sel <- rep(FALSE, n_mar)
    sel[idx] <- TRUE
    SeqArray::seqSetFilter(object, variant.sel = sel, verbose = FALSE)
    gt <- SeqArray::seqGetData(object, "genotype")
    if (length(dim(gt)) == 2L) {
      gt <- array(gt, dim = c(dim(gt), 1L))
    }
    for (j in seq_along(idx)) {
      a1 <- gt[1L, , j]
      a2 <- gt[2L, , j]
      observed <- !is.na(a1) & !is.na(a2)
      miss[idx[[j]]] <- 1 - mean(observed)
      if (!any(observed)) {
        maf[idx[[j]]] <- 0
      } else {
        dose <- a1[observed] + a2[observed]
        freq <- mean(dose) / 2
        maf[idx[[j]]] <- min(freq, 1 - freq)
      }
    }
  }
  list(missing = miss, maf = maf)
}

.multi_site_qc <- function(object, multi_gds_fn, missing, maf) {
  gds <- .open_multi_gds(multi_gds_fn)
  on.exit(SeqArray::seqClose(gds), add = TRUE)
  .assert_multi_samples(object, gds)
  geno <- SeqArray::seqGetData(gds, "genotype")
  n_var <- dim(geno)[3L]
  miss <- numeric(n_var)
  site_maf <- numeric(n_var)
  for (j in seq_len(n_var)) {
    a1 <- geno[1L, , j]
    a2 <- geno[2L, , j]
    observed <- !is.na(a1) & !is.na(a2)
    miss[j] <- 1 - mean(observed)
    alleles <- c(a1[observed], a2[observed])
    if (!length(alleles)) {
      site_maf[j] <- 0
    } else {
      freq <- max(tabulate(alleles + 1L)) / length(alleles)
      site_maf[j] <- 1 - freq
    }
  }
  keep <- is.finite(miss) & miss <= missing & site_maf >= maf
  allele <- as.character(SeqArray::seqGetData(gds, "allele"))
  list(
    keep = keep,
    missing = miss,
    maf = site_maf,
    allele = allele,
    ref = sub(",.*$", "", allele),
    alt = strsplit(sub("^[^,]*,", "", allele), ",", fixed = TRUE),
    chromosome = as.character(SeqArray::seqGetData(gds, "chromosome")),
    position = as.integer(SeqArray::seqGetData(gds, "position")),
    id = as.character(SeqArray::seqGetData(gds, "annotation/id")),
    genotype = geno
  )
}

.multi_alt_dosage <- function(geno_site) {
  a1 <- geno_site[1L, ]
  a2 <- geno_site[2L, ]
  n_alt <- suppressWarnings(max(c(a1, a2), na.rm = TRUE))
  if (!is.finite(n_alt) || n_alt < 1L) {
    return(matrix(numeric(), nrow = length(a1), ncol = 0L))
  }
  out <- matrix(NA_real_, nrow = length(a1), ncol = as.integer(n_alt))
  observed <- !is.na(a1) & !is.na(a2)
  for (k in seq_len(ncol(out))) {
    dose <- as.numeric(a1 == k) + as.numeric(a2 == k)
    dose[!observed] <- NA_real_
    out[, k] <- dose
  }
  out
}

.recode_binary_pheno <- function(y) {
  y <- as.numeric(y)
  obs <- sort(unique(y[is.finite(y)]))
  if (length(obs) < 2L) {
    return(y)
  }
  if (length(obs) > 2L) {
    stop("A binary phenotype must have exactly two observed values.", call. = FALSE)
  }
  if (all(obs %in% c(0, 1))) {
    return(y)
  }
  y[is.finite(y) & y == obs[[1L]]] <- 0
  y[is.finite(y) & y == obs[[2L]]] <- 1
  y
}

.exclude_multiallelic_markers <- function(object) {
  allele_n <- .allele_n(GBScleanR::getAllele(object, valid = FALSE))
  if (any(allele_n != 2L)) {
    GBScleanR::validMar(object) <- .valid_mar(object) & allele_n == 2L
  }
  invisible(object)
}
