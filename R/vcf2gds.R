#' Convert one VCF into a biallelic GDS and an optional multi-allelic GDS
#'
#' Reads the VCF once with [SeqArray::seqVCF2GDS()]. Sites with exactly one ALT
#' (SNP or indel) go to \code{out_biallelic}. Sites with two or more ALT alleles
#' go to \code{out_multi}. Sites with no ALT go to neither file. INFO and FORMAT
#' fields are kept. The multi-allelic file stores SeqArray allele indexes and
#' must be opened with [SeqArray::seqOpen()], not [GBScleanR::loadGDS()].
#'
#' @param vcf_fn Input VCF path.
#' @param out_biallelic Output path for the biallelic GDS.
#' @param out_multi Output path for the multi-allelic GDS. When \code{NULL},
#'   a sibling path is used only if the VCF contains multi-allelic sites.
#' @param overwrite Replace existing outputs.
#' @param verbose Print conversion progress.
#' @return A list with \code{biallelic}, \code{multi}, and sample IDs.
#' @export
vcf2gds <- function(vcf_fn,
                    out_biallelic,
                    out_multi = NULL,
                    overwrite = FALSE,
                    verbose = TRUE) {
  if (!file.exists(vcf_fn)) {
    stop("VCF not found: ", vcf_fn, call. = FALSE)
  }
  if (file.exists(out_biallelic) && !isTRUE(overwrite)) {
    stop(out_biallelic, " already exists. Set overwrite = TRUE.", call. = FALSE)
  }
  tmp <- tempfile(fileext = ".gds")
  on.exit(unlink(c(tmp, paste0(tmp, ".progress.txt"))), add = TRUE)
  SeqArray::seqVCF2GDS(
    vcf.fn = vcf_fn,
    out.fn = tmp,
    info.import = NULL,
    fmt.import = NULL,
    ignore.chr.prefix = "",
    verbose = verbose
  )
  gds <- SeqArray::seqOpen(tmp)
  on.exit(SeqArray::seqClose(gds), add = TRUE)
  allele <- SeqArray::seqGetData(gds, "allele")
  n_alt <- lengths(strsplit(as.character(allele), ",", fixed = TRUE)) - 1L
  sample_id <- as.character(SeqArray::seqGetData(gds, "sample.id"))
  bi <- which(n_alt == 1L)
  multi <- which(n_alt >= 2L)
  if (!length(bi)) {
    stop("The VCF has no biallelic sites.", call. = FALSE)
  }
  if (file.exists(out_biallelic)) {
    unlink(out_biallelic)
  }
  SeqArray::seqSetFilter(gds, variant.sel = bi, verbose = FALSE)
  SeqArray::seqExport(gds, out_biallelic, verbose = verbose)
  SeqArray::seqSetFilter(gds, verbose = FALSE)

  multi_path <- NULL
  if (length(multi)) {
    if (is.null(out_multi) || !nzchar(out_multi)) {
      out_multi <- sub("\\.gds$", "_multi.gds", out_biallelic, ignore.case = TRUE)
    }
    if (file.exists(out_multi) && !isTRUE(overwrite)) {
      stop(out_multi, " already exists. Set overwrite = TRUE.", call. = FALSE)
    }
    if (file.exists(out_multi)) {
      unlink(out_multi)
    }
    SeqArray::seqSetFilter(gds, variant.sel = multi, verbose = FALSE)
    SeqArray::seqExport(gds, out_multi, verbose = verbose)
    multi_path <- normalizePath(out_multi, winslash = "/", mustWork = TRUE)
    multi_gds <- SeqArray::seqOpen(multi_path)
    multi_samples <- as.character(SeqArray::seqGetData(multi_gds, "sample.id"))
    SeqArray::seqClose(multi_gds)
    if (!identical(sample_id, multi_samples)) {
      stop("Sample IDs differ between the biallelic and multi-allelic GDS.", call. = FALSE)
    }
  }
  list(
    biallelic = normalizePath(out_biallelic, winslash = "/", mustWork = TRUE),
    multi = multi_path,
    sample_id = sample_id,
    n_biallelic = length(bi),
    n_multi = length(multi)
  )
}

.open_multi_gds <- function(multi_gds_fn) {
  if (is.null(multi_gds_fn) || !nzchar(multi_gds_fn) || !file.exists(multi_gds_fn)) {
    stop("Multi-allelic GDS not found: ", multi_gds_fn, call. = FALSE)
  }
  SeqArray::seqOpen(multi_gds_fn, readonly = TRUE)
}

.assert_multi_samples <- function(object, multi_gds) {
  left <- as.character(GBScleanR::getSamID(object))
  right <- as.character(SeqArray::seqGetData(multi_gds, "sample.id"))
  if (!identical(left, right)) {
    stop("Sample IDs differ between the biallelic GDS and the multi-allelic GDS.", call. = FALSE)
  }
  invisible(TRUE)
}

.allele_split <- function(allele) {
  allele <- as.character(allele)
  out <- vector("list", length(allele))
  comma <- grepl(",", allele, fixed = TRUE)
  if (any(comma)) {
    out[comma] <- strsplit(allele[comma], ",", fixed = TRUE)
  }
  if (any(!comma)) {
    out[!comma] <- strsplit(allele[!comma], "/", fixed = TRUE)
  }
  out
}

.allele_n <- function(allele) {
  lengths(.allele_split(allele))
}

.allele_ref <- function(allele) {
  vapply(.allele_split(allele), function(part) {
    if (length(part)) part[[1L]] else NA_character_
  }, character(1))
}

.allele_alt <- function(allele) {
  vapply(.allele_split(allele), function(part) {
    if (length(part) >= 2L) part[[2L]] else NA_character_
  }, character(1))
}
