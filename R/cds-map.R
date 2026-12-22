# Map markers to CDS exons. Do not use .gff_gene_windows().

.norm_chr <- function(x) {
  sub("^chr", "", as.character(x), ignore.case = TRUE)
}

.gff_cds_gene_map <- function(gff) {
  empty_cds <- data.frame(
    gene_id = character(),
    chr = character(),
    start = integer(),
    end = integer(),
    stringsAsFactors = FALSE
  )
  empty_unmapped <- empty_cds
  genes <- data.frame(
    gene_id = character(),
    chr = character(),
    gene_start = integer(),
    stringsAsFactors = FALSE
  )
  if (is.null(gff) || !inherits(gff, "GRanges") || !length(gff)) {
    return(list(cds = empty_cds, genes = genes, unmapped = empty_unmapped))
  }
  md <- S4Vectors::mcols(gff)
  typ <- as.character(md$type %||% md$Type %||% "")
  gene_i <- grepl("^gene$", typ, ignore.case = TRUE)
  if (any(gene_i)) {
    gg <- gff[gene_i]
    gid <- as.character(S4Vectors::mcols(gg)$ID %||% S4Vectors::mcols(gg)$gene_id %||% "")
    genes <- data.frame(
      gene_id = gid,
      chr = .norm_chr(GenomeInfoDb::seqnames(gg)),
      gene_start = as.integer(BiocGenerics::start(gg)),
      stringsAsFactors = FALSE
    )
    genes <- genes[nzchar(genes$gene_id), , drop = FALSE]
  }

  cds_i <- grepl("^CDS$", typ, ignore.case = TRUE)
  if (!any(cds_i)) {
    return(list(cds = empty_cds, genes = genes, unmapped = empty_unmapped))
  }
  cds <- gff[cds_i]
  cds_parent <- as.character(S4Vectors::mcols(cds)$Parent %||% "")
  mrna_i <- grepl("mRNA|transcript", typ, ignore.case = TRUE)
  tx_to_gene <- character()
  if (any(mrna_i)) {
    mr <- gff[mrna_i]
    tx_id <- as.character(S4Vectors::mcols(mr)$ID %||% "")
    tx_parent <- trimws(sub(",.*$", "", as.character(S4Vectors::mcols(mr)$Parent %||% "")))
    keep <- nzchar(tx_id) & nzchar(tx_parent)
    tx_to_gene <- stats::setNames(tx_parent[keep], tx_id[keep])
  }
  first_parent <- trimws(sub(",.*$", "", cds_parent))
  mapped <- unname(tx_to_gene[first_parent])
  # CDS maps to a gene only through a transcript Parent. Do not widen windows.
  gene_for_cds <- ifelse(!is.na(mapped) & nzchar(mapped), mapped, NA_character_)
  chr <- .norm_chr(GenomeInfoDb::seqnames(cds))
  start <- as.integer(BiocGenerics::start(cds))
  end <- as.integer(BiocGenerics::end(cds))
  ok <- !is.na(gene_for_cds) & nzchar(gene_for_cds)
  unmapped <- data.frame(
    gene_id = first_parent[!ok],
    chr = chr[!ok],
    start = start[!ok],
    end = end[!ok],
    stringsAsFactors = FALSE
  )
  cds_df <- data.frame(
    gene_id = gene_for_cds[ok],
    chr = chr[ok],
    start = start[ok],
    end = end[ok],
    stringsAsFactors = FALSE
  )
  if (!nrow(genes) && nrow(cds_df)) {
    starts <- tapply(cds_df$start, cds_df$gene_id, min)
    genes <- data.frame(
      gene_id = names(starts),
      chr = cds_df$chr[match(names(starts), cds_df$gene_id)],
      gene_start = as.integer(starts),
      stringsAsFactors = FALSE
    )
  }
  list(cds = cds_df, genes = genes, unmapped = unmapped)
}

.markers_in_cds <- function(chr, pos, cds_df) {
  hit <- rep(FALSE, length(pos))
  if (!length(pos) || !nrow(cds_df)) {
    return(hit)
  }
  chr <- .norm_chr(chr)
  for (i in seq_len(nrow(cds_df))) {
    hit <- hit | (chr == cds_df$chr[[i]] & pos >= cds_df$start[[i]] & pos <= cds_df$end[[i]])
  }
  hit
}
