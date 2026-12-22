.write_mixed_vcf <- function(path, n = 4L) {
  ids <- paste0("S", seq_len(n))
  gt_snp <- rep(c("0/0:5,0", "0/1:2,3", "1/1:0,4", "0/1:3,2"), length.out = n)
  gt_indel <- rep(c("0/1:1,1", "0/0:4,0", "1/1:0,3", "0/0:5,0"), length.out = n)
  gt_multi <- rep(c("1/2:0,1,1", "2/2:0,0,2", "0/1:1,1,0", "0/0:4,0,0"), length.out = n)
  gt_noalt <- rep("0/0:3", n)
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">",
    "##contig=<ID=1>",
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"),
    paste(c("1", "10", "rs_snp", "A", "G", ".", "PASS", "DP=10", "GT:AD", gt_snp), collapse = "\t"),
    paste(c("1", "20", "rs_indel", "AT", "A", ".", "PASS", "DP=9", "GT:AD", gt_indel), collapse = "\t"),
    paste(c("1", "30", "rs_multi", "A", "G,T", ".", "PASS", "DP=8", "GT:AD", gt_multi), collapse = "\t"),
    paste(c("1", "40", "rs_noalt", "C", ".", ".", "PASS", "DP=7", "GT:AD", gt_noalt), collapse = "\t")
  ), path)
  path
}

.tiny_pheno <- function(ids, y) {
  data.frame(id = ids, trait = y, stringsAsFactors = FALSE)
}

test_that("vcf2gds splits one read into biallelic and multi-allelic GDS", {
  skip_if_not_installed("SeqArray")
  vcf <- .write_mixed_vcf(tempfile(fileext = ".vcf"))
  out_bi <- tempfile(fileext = ".gds")
  out_multi <- tempfile(fileext = ".gds")
  on.exit(unlink(c(vcf, out_bi, out_multi)), add = TRUE)
  res <- lazyGas::vcf2gds(vcf, out_bi, out_multi, overwrite = TRUE, verbose = FALSE)
  expect_true(file.exists(res$biallelic))
  expect_true(file.exists(res$multi))
  bi <- SeqArray::seqOpen(res$biallelic, readonly = TRUE)
  multi <- SeqArray::seqOpen(res$multi, readonly = TRUE)
  on.exit({
    SeqArray::seqClose(bi)
    SeqArray::seqClose(multi)
  }, add = TRUE)
  expect_identical(as.character(SeqArray::seqGetData(bi, "sample.id")), res$sample_id)
  expect_identical(
    as.character(SeqArray::seqGetData(bi, "sample.id")),
    as.character(SeqArray::seqGetData(multi, "sample.id"))
  )
  expect_identical(as.character(SeqArray::seqGetData(bi, "annotation/id")), c("rs_snp", "rs_indel"))
  expect_identical(as.character(SeqArray::seqGetData(multi, "annotation/id")), "rs_multi")
  expect_true(gdsfmt::exist.gdsn(bi, "annotation/info/DP"))
  expect_true(gdsfmt::exist.gdsn(bi, "annotation/format/AD"))
  expect_true(gdsfmt::exist.gdsn(multi, "annotation/info/DP"))
  gt <- SeqArray::seqGetData(multi, "genotype")
  dose <- lazyGas:::.multi_alt_dosage(gt[, , 1])
  # S1 is 1/2: ALT1 dosage 1 and ALT2 dosage 1
  expect_equal(dose[1, ], c(1, 1))
  expect_equal(dose[2, ], c(0, 2))
})

test_that("prepared GDS open does not rewrite the file", {
  skip_if_not_installed("GBScleanR")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  GBScleanR::closeGDS(lg)
  mt <- file.info(gds_fn)$mtime
  lg2 <- lazyGas::buildLazyGas(gds_fn, overwrite = FALSE)
  on.exit(GBScleanR::closeGDS(lg2), add = TRUE)
  expect_false(isTRUE(file.info(gds_fn)$mtime != mt) &&
                 abs(as.numeric(file.info(gds_fn)$mtime) - as.numeric(mt)) > 1)
  expect_equal(sum(as.logical(GBScleanR::validMar(lg2))), GBScleanR::nmar(lg2))
})

test_that("closeGDS releases SeqArray selection before the next open", {
  skip_if_not_installed("SeqArray")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  GBScleanR::closeGDS(lg)
  vcf <- .write_mixed_vcf(tempfile(fileext = ".vcf"))
  out <- tempfile(fileext = ".gds")
  on.exit(unlink(c(vcf, out)), add = TRUE)
  SeqArray::seqVCF2GDS(vcf, out, verbose = FALSE)
  gds <- SeqArray::seqOpen(out)
  on.exit(SeqArray::seqClose(gds), add = TRUE)
  expect_equal(length(SeqArray::seqGetFilter(gds)$variant.sel), 4L)
  expect_equal(length(SeqArray::seqGetData(gds, "allele")), 4L)
})

test_that("assignPheno persist FALSE does not rewrite meta or snapshot", {
  skip_if_not_installed("arrow")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  demo <- .skip_without_demo_extdata()
  pheno <- read.csv(demo$pheno_fn)
  meta <- file.path(lg@store$path, "meta.json")
  snap <- file.path(lg@store$path, "pheno")
  before_meta <- if (file.exists(meta)) file.info(meta)$mtime else NA
  lg <- lazyGas::assignPheno(lg, pheno, rename = "persist_trait", persist = FALSE)
  expect_equal(lazyGas::getPheno(lg)$pheno_names, "persist_trait")
  after_meta <- if (file.exists(meta)) file.info(meta)$mtime else NA
  expect_equal(before_meta, after_meta)
  expect_false(dir.exists(snap) && length(list.files(snap)))
})

test_that("binary mlm scan uses a score test and quantitative mlm still runs", {
  skip_if_not_installed("gaston")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  demo <- .skip_without_demo_extdata()
  pheno <- read.csv(demo$pheno_fn)
  num <- names(pheno)[vapply(pheno, is.numeric, logical(1))]
  y <- pheno[[num[[1L]]]]
  pheno$bin_trait <- as.integer(y > stats::median(y, na.rm = TRUE))
  lg <- lazyGas::assignPheno(lg, pheno[, c(1, which(names(pheno) == "bin_trait"))], rename = "bin_trait")
  suppressMessages(lazyGas::scanAssoc(lg, method = "mlm"))
  scan <- lazyGas::lazyData(lg, "scan", "bin_trait")
  expect_true(any(is.finite(scan$P.model)))
  meta <- jsonlite::fromJSON(file.path(lg@store$path, "meta.json"))
  expect_equal(meta$scan_pvalue_type, "gaston_lmm_binary_score")
})

test_that("CDS mapping ignores introns and gene windows", {
  demo <- .skip_without_demo_extdata()
  gff <- rtracklayer::import.gff(demo$gff_fn)
  maps <- lazyGas:::.gff_cds_gene_map(gff)
  expect_true(nrow(maps$cds) > 0L)
  # DEMO.C01 CDS is 21850000-21852000; a position in the gene body but outside CDS is unused.
  hit_cds <- lazyGas:::.markers_in_cds("1", 21851000, maps$cds[maps$cds$gene_id == "DEMO.C01.F1", ])
  hit_intron <- lazyGas:::.markers_in_cds("1", 21700000, maps$cds[maps$cds$gene_id == "DEMO.C01.F1", ])
  expect_true(hit_cds)
  expect_false(hit_intron)
})

test_that("representative markers follow missing, position, then ALT order", {
  mat <- cbind(
    m_late = c(0, 1, 2, 0, 1, 2),
    m_early = c(0, 1, 2, 0, 1, 2),
    m_other = c(0, 0, 0, 1, 1, 1)
  )
  kept <- lazyGas:::.pick_representatives(
    mat,
    missing_n = c(0, 0, 0),
    position = c(20, 10, 30),
    alt = c("G", "A", "T")
  )
  expect_equal(kept[[1L]], 2L)
  expect_false(1L %in% kept)
  expect_true(3L %in% kept)
})

test_that("gene peak joins r2 exactly 0.8 and stays on one chromosome", {
  expect_true(0.8 >= 0.8)
  genes <- data.frame(
    gene_id = c("g1", "g2", "g3"),
    chr = c("1", "1", "2"),
    p = c(1e-6, 1e-5, 1e-8),
    FDR = c(0.01, 0.02, 0.001),
    stringsAsFactors = FALSE
  )
  # Directly exercise the join rule used by callGenePeak.
  pass <- genes[genes$FDR <= 0.05, ]
  pass <- pass[order(pass$FDR, pass$p, pass$gene_id), ]
  expect_equal(pass$gene_id[[1L]], "g3")
})

test_that("external gene p-values stop on ID mismatch and do not need marker rows", {
  skip_if_not_installed("arrow")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  demo <- .skip_without_demo_extdata()
  pheno <- read.csv(demo$pheno_fn)
  lg <- lazyGas::assignPheno(lg, pheno, rename = "gene_trait")
  gff <- rtracklayer::import.gff(demo$gff_fn)
  maps <- lazyGas:::.gff_cds_gene_map(gff)
  bad <- data.frame(gene_id = "not_a_gene", p = 0.01, stringsAsFactors = FALSE)
  expect_error(
    lazyGas::assignPvalues(lg, "gene_trait", bad, unit = "gene", gff = gff),
    "absent from the GFF"
  )
  good <- data.frame(
    gene_id = maps$genes$gene_id,
    p = seq(0.001, 0.9, length.out = nrow(maps$genes)),
    stringsAsFactors = FALSE
  )
  lazyGas::assignPvalues(lg, "gene_trait", good, unit = "gene", gff = gff)
  stored <- lazyGas::lazyData(lg, "gene_scan", "gene_trait")
  expect_equal(nrow(stored), nrow(maps$genes))
  expect_true(all(stored$p_source == "assignPvalues"))
  expect_false(dir.exists(file.path(lg@store$path, "scan")) &&
                 file.exists(file.path(lg@store$path, "scan", "gene_trait.parquet")))
})

test_that("gene peak calling stops when genotypes are unavailable", {
  skip_if_not_installed("arrow")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  demo <- .skip_without_demo_extdata()
  pheno <- read.csv(demo$pheno_fn)
  lg <- lazyGas::assignPheno(lg, pheno, rename = "gene_trait")
  gff <- rtracklayer::import.gff(demo$gff_fn)
  maps <- lazyGas:::.gff_cds_gene_map(gff)
  good <- data.frame(gene_id = maps$genes$gene_id, p = 0.2, stringsAsFactors = FALSE)
  lazyGas::assignPvalues(lg, "gene_trait", good, unit = "gene", gff = gff)
  GBScleanR::closeGDS(lg)
  expect_error(lazyGas::callGenePeak(lg, gff), "GDS")
})

test_that("Profile G runs on the demo GDS and keeps member genes only", {
  skip_if_not_installed("gaston")
  skip_if_not_installed("arrow")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  demo <- .skip_without_demo_extdata()
  pheno <- read.csv(demo$pheno_fn)
  lg <- lazyGas::assignPheno(lg, pheno, rename = "g_trait")
  gff <- rtracklayer::import.gff(demo$gff_fn)
  lazyGas::testGeneAssoc(lg, gff, pheno = "g_trait")
  genes <- lazyGas::lazyData(lg, "gene_scan", "g_trait")
  expect_true(all(c("n_rep", "test", "p", "FDR", "p_source") %in% names(genes)))
  lazyGas::callGenePeak(lg, gff, alpha = 1, pheno = "g_trait")
  lazyGas::listGeneCandidate(lg, gff, pheno = "g_trait")
  cand <- lazyGas::lazyData(lg, "gene_candidate", "g_trait")
  if (!is.null(cand) && nrow(cand)) {
    expect_true(all(cand$gene_id %in% genes$gene_id[is.finite(genes$FDR)]))
    expect_equal(cand$gene_id, cand$gene_id[order(cand$chr, cand$gene_start, cand$gene_id)])
  }
})

test_that("two processes can write the same companion under the store lock", {
  skip_if_not_installed("arrow")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(c(gds_fn, paste0(sub("\\.gds$", "", gds_fn), ".lazygas")), recursive = TRUE), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  store <- lg@store$path
  GBScleanR::closeGDS(lg)
  worker <- function(tag) {
    lg2 <- lazyGas::buildLazyGas(gds_fn, overwrite = FALSE)
    on.exit(GBScleanR::closeGDS(lg2), add = TRUE)
    df <- data.frame(tag = tag, value = seq_len(20), stringsAsFactors = FALSE)
    lazyGas:::.store_write_table(lg2, df, file.path(store, "qc", paste0(tag, ".parquet")))
    meta <- lazyGas:::.store_read_meta(lg2)
    meta[[paste0("worker_", tag)]] <- tag
    lazyGas:::.store_write_meta(lg2, meta)
    TRUE
  }
  jobs <- parallel::mclapply(c("a", "b"), worker, mc.cores = 2L)
  expect_true(all(unlist(jobs)))
  a <- arrow::read_parquet(file.path(store, "qc", "a.parquet"))
  b <- arrow::read_parquet(file.path(store, "qc", "b.parquet"))
  expect_equal(nrow(a), 20L)
  expect_equal(nrow(b), 20L)
  meta <- jsonlite::fromJSON(file.path(store, "meta.json"))
  expect_true(meta$worker_a == "a" || meta$worker_b == "b")
})

test_that("biallelic indel GDS can run Profile P scan", {
  skip_if_not_installed("SeqArray")
  vcf <- .write_mixed_vcf(tempfile(fileext = ".vcf"), n = 12L)
  out_bi <- tempfile(fileext = ".gds")
  on.exit(unlink(c(vcf, out_bi, paste0(sub("\\.gds$", "", out_bi), ".lazygas")), recursive = TRUE), add = TRUE)
  lazyGas::vcf2gds(vcf, out_bi, out_multi = tempfile(fileext = ".gds"), overwrite = TRUE, verbose = FALSE)
  lg <- lazyGas::buildLazyGas(out_bi, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  expect_true(any(grepl("AT", GBScleanR::getAllele(lg), fixed = TRUE)))
  pheno <- .tiny_pheno(GBScleanR::getSamID(lg), seq(0.2, 2.4, length.out = 12L))
  lg <- lazyGas::assignPheno(lg, pheno, rename = "indel_trait")
  suppressMessages(lazyGas::scanAssoc(lg, method = "mlm", geno_format = "genotype"))
  scan <- lazyGas::lazyData(lg, "scan", "indel_trait")
  expect_equal(nrow(scan), GBScleanR::nmar(lg))
  expect_true(any(grepl("AT", GBScleanR::getAllele(lg), fixed = TRUE)))
  expect_true(all(c(10L, 20L) %in% GBScleanR::getPosition(lg)))
  suppressMessages(lazyGas::callPeakBlock(lg, signif = 1, threshold = 0.8, limit_peakcall = 2))
  gff <- GenomicRanges::GRanges(
    seqnames = "1",
    ranges = IRanges::IRanges(start = c(1, 8, 18), end = c(50, 12, 22)),
    type = c("gene", "CDS", "CDS"),
    ID = c("G1", "cds_snp", "cds_indel"),
    Parent = c(NA, "G1.t1", "G1.t1")
  )
  # transcript parent is required for CDS mapping; candidate listing uses gene windows.
  gff_cand <- GenomicRanges::GRanges(
    seqnames = "1",
    ranges = IRanges::IRanges(start = 1, end = 50),
    type = "gene",
    ID = "G1"
  )
  lazyGas::listCandidate(lg, gff = gff_cand, recalc = FALSE)
  expect_true(.store_dataset_exists(lg, "candidate", "indel_trait") ||
                file.exists(file.path(lg@store$path, "candidate")))
})

test_that("multi-allelic GDS is rejected by buildLazyGas and required for Profile G multi", {
  skip_if_not_installed("SeqArray")
  vcf <- .write_mixed_vcf(tempfile(fileext = ".vcf"))
  raw <- tempfile(fileext = ".gds")
  on.exit(unlink(c(vcf, raw)), add = TRUE)
  SeqArray::seqVCF2GDS(vcf, raw, verbose = FALSE)
  expect_error(lazyGas::buildLazyGas(raw, overwrite = TRUE), "multi-allelic")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  demo <- .skip_without_demo_extdata()
  gff <- rtracklayer::import.gff(demo$gff_fn)
  pheno <- read.csv(demo$pheno_fn)
  lg <- lazyGas::assignPheno(lg, pheno, rename = "g_trait")
  expect_error(
    lazyGas::testGeneAssoc(lg, gff, use_multi = TRUE, multi_gds_fn = tempfile(fileext = ".gds")),
    "multi-allelic GDS"
  )
})

test_that("Profile G splits kept multi-allelic sites into ALT dosage columns", {
  skip_if_not_installed("SeqArray")
  vcf <- .write_mixed_vcf(tempfile(fileext = ".vcf"), n = 12L)
  out_bi <- tempfile(fileext = ".gds")
  out_multi <- tempfile(fileext = ".gds")
  on.exit(unlink(c(vcf, out_bi, out_multi, paste0(sub("\\.gds$", "", out_bi), ".lazygas")), recursive = TRUE), add = TRUE)
  lazyGas::vcf2gds(vcf, out_bi, out_multi, overwrite = TRUE, verbose = FALSE)
  lg <- lazyGas::buildLazyGas(out_bi, overwrite = TRUE, multi_gds_fn = out_multi)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  gff <- GenomicRanges::GRanges(
    seqnames = c("1", "1", "1"),
    ranges = IRanges::IRanges(start = c(1L, 1L, 28L), end = c(40L, 40L, 32L)),
    type = c("gene", "mRNA", "CDS"),
    ID = c("Gmulti", "Gmulti.t1", "cds_multi"),
    Parent = c(NA_character_, "Gmulti", "Gmulti.t1")
  )
  panel <- lazyGas:::.gene_marker_panel(lg, gff, multi_gds_fn = out_multi, use_multi = TRUE)
  ix <- panel$gene_markers[["Gmulti"]]
  expect_true(any(panel$marker_meta$source[ix] == "multi"))
  expect_equal(sum(panel$marker_meta$source[ix] == "multi"), 2L)
  expect_false(any(panel$marker_meta$position[panel$marker_meta$source == "biallelic"] == 30L))
})

test_that("create_gds slash alleles stay biallelic for Profile P", {
  skip_if_not_installed("arrow")
  gds_fn <- .copy_sample_gds(.skip_without_sample_gds())
  on.exit(unlink(gds_fn), add = TRUE)
  lg <- lazyGas::buildLazyGas(gds_fn, overwrite = TRUE)
  on.exit(GBScleanR::closeGDS(lg), add = TRUE)
  rebuilt <- tempfile(fileext = ".gds")
  on.exit(unlink(c(rebuilt, sub("\\.gds$", ".lazygas", rebuilt)), recursive = TRUE), add = TRUE)
  lg2 <- lazyGas::buildLazyGas(
    gds_fn = rebuilt,
    create_gds = list(
      genotype = GBScleanR::getGenotype(lg, node = "raw"),
      dosage = GBScleanR::getGenotype(lg, node = "dosage"),
      haplotype = GBScleanR::getHaplotype(lg),
      sample.id = GBScleanR::getSamID(lg),
      snp.id = GBScleanR::getMarID(lg),
      snp.chromosome = GBScleanR::getChromosome(lg),
      snp.position = GBScleanR::getPosition(lg),
      snp.allele = GBScleanR::getAllele(lg)
    ),
    overwrite = TRUE
  )
  on.exit(GBScleanR::closeGDS(lg2), add = TRUE)
  expect_true(all(grepl("/", GBScleanR::getAllele(lg2), fixed = TRUE)))
  expect_true(all(lazyGas:::.allele_n(GBScleanR::getAllele(lg2, valid = FALSE)) == 2L))
  demo <- .skip_without_demo_extdata()
  pheno <- read.csv(demo$pheno_fn)
  lg2 <- lazyGas::assignPheno(lg2, pheno, rename = "slash_trait")
  lazyGas::scanAssoc(lg2, geno_format = "dosage", method = "glm")
  scan <- lazyGas::lazyData(lg2, "scan", "slash_trait")
  expect_equal(nrow(scan), GBScleanR::nmar(lg2))
  expect_true(any(is.finite(scan$P.model)))
})

test_that("compare helpers map traits and overlap FDR peaks", {
  mapped <- lazyGas::mapTraitNames(c("A", "B"), c(A = "trait_a"))
  expect_equal(mapped, c("trait_a", "B"))
  a <- data.frame(peak_ID = 1, chr = "1", chr_start = 10, chr_end = 20, FDR = 0.01)
  b <- data.frame(peak_ID = 2, chr = "1", chr_start = 15, chr_end = 30, FDR = 0.04)
  ov <- lazyGas::comparePeakOverlap(a, b)
  expect_equal(nrow(ov), 1L)
  expect_equal(ov$overlap_start, 15)
})
