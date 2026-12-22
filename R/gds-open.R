# Open a biallelic GDS without letting every shard rewrite it.
#
# GBScleanR::loadGDS() runs seqOptimize() whenever annotation/format/AD/~data
# is absent, even after genotype/~data exists. After one locked preparation,
# later opens rebuild the GBScleanR object from a read-only SeqArray handle.

.gds_node_dim <- function(gds, path) {
  if (!gdsfmt::exist.gdsn(gds, path)) {
    return(NULL)
  }
  gdsfmt::objdesp.gdsn(gdsfmt::index.gdsn(gds, path))$dim
}

.gds_is_prepared <- function(gds_fn) {
  gds <- gdsfmt::openfn.gds(gds_fn, readonly = TRUE)
  on.exit(gdsfmt::closefn.gds(gds), add = TRUE)
  nodes <- gdsfmt::ls.gdsn(gds, recursive = TRUE)
  optimized <- "genotype/~data" %in% nodes
  format_paths <- c(
    "annotation/format/FGT/data",
    "annotation/format/CGT/data",
    "annotation/format/HAP/data"
  )
  dims_ok <- TRUE
  for (path in format_paths) {
    dim <- .gds_node_dim(gds, path)
    if (!is.null(dim) && length(dim) != 3L) {
      dims_ok <- FALSE
    }
  }
  isTRUE(optimized) && isTRUE(dims_ok)
}

.gds_has_multiallelic <- function(gds_fn) {
  gds <- SeqArray::seqOpen(gds_fn, readonly = TRUE)
  on.exit(SeqArray::seqClose(gds), add = TRUE)
  allele <- SeqArray::seqGetData(gds, "allele")
  any(.allele_n(allele) > 2L)
}

.open_prepared_gds <- function(gds_fn, load_filter = TRUE, ploidy = 2L) {
  gds <- SeqArray::seqOpen(gds_fn, readonly = TRUE)
  dim <- SeqArray::seqSummary(gds, varname = "genotype", verbose = FALSE)$dim
  marker <- data.frame(valid = rep(TRUE, dim[[3L]]))
  sample <- data.frame(valid = rep(TRUE, dim[[2L]]))
  attributes(sample) <- c(attributes(sample), list(ploidy = as.integer(ploidy)))
  object <- methods::new("GbsrGenotypeData")
  methods::S3Part(object, strictS3 = TRUE) <- methods::S3Part(
    gds,
    S3Class = "gds.class",
    strictS3 = TRUE
  )
  object@sample <- sample
  object@marker <- marker
  if (isTRUE(load_filter) && gdsfmt::exist.gdsn(object, "sample.annotation/GFL")) {
    GBScleanR::validSam(object) <- as.logical(
      gdsfmt::read.gdsn(gdsfmt::index.gdsn(object, "sample.annotation/GFL"))
    )
    GBScleanR::validMar(object) <- as.logical(
      gdsfmt::read.gdsn(gdsfmt::index.gdsn(object, "annotation/info/GFL"))
    )
  }
  object
}

.prepare_biallelic_gds <- function(gds_fn, load_filter = TRUE, verbose = FALSE) {
  gds_fn <- normalizePath(gds_fn, winslash = "/", mustWork = TRUE)
  if (.gds_has_multiallelic(gds_fn)) {
    stop(
      "This GDS contains multi-allelic sites. Convert the VCF with vcf2gds() ",
      "and open the biallelic GDS. Do not pass a multi-allelic GDS to loadGDS().",
      call. = FALSE
    )
  }
  if (!.gds_is_prepared(gds_fn)) {
    .with_dir_lock(paste0(gds_fn, ".lazygas.lock"), {
      if (!.gds_is_prepared(gds_fn)) {
        prepared <- GBScleanR::loadGDS(
          x = gds_fn,
          load_filter = load_filter,
          verbose = verbose
        )
        GBScleanR::closeGDS(prepared, verbose = FALSE)
      }
    })
  }
  if (!.gds_is_prepared(gds_fn)) {
    stop("Failed to prepare biallelic GDS: ", gds_fn, call. = FALSE)
  }
  .open_prepared_gds(gds_fn, load_filter = load_filter)
}

.valid_mar <- function(object) {
  as.logical(GBScleanR::validMar(object))
}

.valid_sam <- function(object) {
  as.logical(GBScleanR::validSam(object))
}

.assert_gds_open <- function(object) {
  open <- tryCatch(GBScleanR::isOpenGDS(object), error = function(e) FALSE)
  if (!isTRUE(open)) {
    stop("The GDS connection is closed. Genotypes are required.", call. = FALSE)
  }
  invisible(TRUE)
}
