# Profile G gene tests: representative markers, string / PC tests, P3D, binary score.

.impute_dosage <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  if (!ncol(mat)) {
    return(mat)
  }
  for (j in seq_len(ncol(mat))) {
    miss <- is.na(mat[, j])
    if (any(miss)) {
      mu <- mean(mat[, j], na.rm = TRUE)
      if (!is.finite(mu)) {
        mu <- 0
      }
      mat[miss, j] <- round(mu)
    }
  }
  mat
}

.dosage_r2 <- function(a, b) {
  if (stats::sd(a) == 0 || stats::sd(b) == 0) {
    return(NA_real_)
  }
  stats::cor(a, b)^2
}

.pick_representatives <- function(mat, missing_n, position, alt, r2_cut = 0.99) {
  n <- ncol(mat)
  if (!n) {
    return(integer())
  }
  ord <- order(missing_n, position, alt, seq_len(n))
  kept <- integer()
  for (j in ord) {
    if (!length(kept)) {
      kept <- j
      next
    }
    same <- FALSE
    for (k in kept) {
      r2 <- .dosage_r2(mat[, j], mat[, k])
      if (is.finite(r2) && r2 >= r2_cut) {
        same <- TRUE
        break
      }
    }
    if (!same) {
      kept <- c(kept, j)
    }
  }
  kept
}

.string_haplotypes <- function(mat, min_n = 5L) {
  r <- round(mat)
  r[r < 0] <- 0
  r[r > 2] <- 2
  keys <- apply(r, 1L, function(z) paste(z, collapse = ""))
  tab <- table(keys)
  keep <- names(tab)[tab >= min_n]
  hap <- keys
  hap[!(hap %in% keep)] <- "RARE"
  hap
}

.gene_pcs <- function(mat, cumvar = 0.80, max_pc = 10L) {
  centered <- scale(mat, center = TRUE, scale = FALSE)
  pc <- stats::prcomp(centered, center = FALSE, scale. = FALSE)
  ev <- pc$sdev^2
  if (!length(ev) || sum(ev) <= 0) {
    return(matrix(numeric(), nrow = nrow(mat), ncol = 0L))
  }
  frac <- cumsum(ev) / sum(ev)
  k <- which(frac >= cumvar)[[1L]]
  k <- max(1L, min(as.integer(k), as.integer(max_pc), ncol(pc$x)))
  pc$x[, seq_len(k), drop = FALSE]
}

.genome_kinship_pc1 <- function(object) {
  .assert_gds_open(object)
  keep <- .valid_mar(object) & .allele_n(GBScleanR::getAllele(object, valid = FALSE)) == 2L
  gen <- GBScleanR::getGenotype(object, "raw", valid = FALSE)
  if (!is.matrix(gen)) {
    gen <- matrix(gen, ncol = 1L)
  }
  gen <- gen[, keep, drop = FALSE]
  sample_id <- as.character(GBScleanR::getSamID(object))
  allele <- GBScleanR::getAllele(object, valid = FALSE)[keep]
  fam <- data.frame(
    famid = sample_id, id = sample_id, father = 0, mother = 0,
    sex = 0, pheno = 0, stringsAsFactors = FALSE
  )
  bim <- data.frame(
    chr = as.numeric(factor(GBScleanR::getChromosome(object, valid = FALSE)[keep])),
    id = GBScleanR::getMarID(object, valid = FALSE)[keep],
    dist = 0,
    pos = GBScleanR::getPosition(object, valid = FALSE)[keep],
    A1 = .allele_ref(allele),
    A2 = .allele_alt(allele),
    stringsAsFactors = FALSE
  )
  bed <- gaston::as.bed.matrix(x = gen, fam = fam, bim = bim)
  k <- gaston::GRM(bed)
  pc1 <- eigen(k, symmetric = TRUE)$vectors[, 1L]
  list(K = k, pc1 = as.numeric(pc1), sample_id = sample_id)
}

.fit_quantitative_null <- function(y, pc1, K) {
  ok <- is.finite(y) & is.finite(pc1)
  if (sum(ok) <= 2L) {
    return(NULL)
  }
  fit <- tryCatch(
    gaston::lmm.aireml(
      Y = y[ok],
      X = cbind(1, pc1[ok]),
      K = K[ok, ok, drop = FALSE],
      verbose = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(fit) || !is.finite(fit$sigma2) || !is.finite(fit$tau)) {
    return(NULL)
  }
  list(
    ok = ok,
    vg = as.numeric(fit$tau) * as.numeric(fit$sigma2),
    ve = as.numeric(fit$sigma2)
  )
}

.p3d_ftest <- function(y, Xextra, null, pc1, K) {
  use <- null$ok & is.finite(y) & stats::complete.cases(Xextra)
  n <- sum(use)
  yy <- y[use]
  pc <- pc1[use]
  X0 <- cbind(1, pc)
  Xf <- cbind(X0, Xextra[use, , drop = FALSE])
  qr0 <- qr(X0)
  X0 <- X0[, qr0$pivot[seq_len(qr0$rank)], drop = FALSE]
  qrf <- qr(Xf)
  Xf <- Xf[, qrf$pivot[seq_len(qrf$rank)], drop = FALSE]
  df1 <- ncol(Xf) - ncol(X0)
  if (df1 < 1L || n <= ncol(Xf)) {
    return(NA_real_)
  }
  Ks <- K[use, use, drop = FALSE]
  eig <- eigen(null$vg * Ks + diag(null$ve, n), symmetric = TRUE)
  evals <- pmax(eig$values, 1e-8)
  W <- sweep(t(eig$vectors), 1L, sqrt(evals), "/")
  yw <- as.numeric(W %*% yy)
  rss <- function(Xw) {
    fit <- qr.fitted(qr(Xw), yw)
    sum((yw - fit)^2)
  }
  rss0 <- rss(W %*% X0)
  rssf <- rss(W %*% Xf)
  dff <- n - ncol(Xf)
  if (dff <= 0 || rssf <= 0 || rss0 < rssf) {
    return(NA_real_)
  }
  fstat <- ((rss0 - rssf) / df1) / (rssf / dff)
  stats::pf(fstat, df1, dff, lower.tail = FALSE)
}

.fit_binary_null <- function(y, pc1, K) {
  ok <- is.finite(y) & is.finite(pc1)
  if (length(unique(y[ok])) < 2L || sum(ok) <= 2L) {
    return(NULL)
  }
  fit <- tryCatch(
    gaston::logistic.mm.aireml(
      Y = y[ok],
      X = cbind(1, pc1[ok]),
      K = K[ok, ok, drop = FALSE],
      get.P = TRUE,
      verbose = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(fit) || is.null(fit$P)) {
    return(NULL)
  }
  list(ok = ok, fit = fit, X = cbind(1, pc1[ok]), y = y[ok])
}

.binary_score_p <- function(Xextra, null) {
  use_extra <- stats::complete.cases(Xextra)
  # null already restricted to finite phenotype / PC1
  if (!all(use_extra[null$ok])) {
    return(NA_real_)
  }
  x <- as.matrix(Xextra[null$ok, , drop = FALSE])
  qrx <- qr(x)
  if (qrx$rank < 1L) {
    return(NA_real_)
  }
  x <- x[, qrx$pivot[seq_len(qrx$rank)], drop = FALSE]
  fit <- null$fit
  omega <- as.numeric(fit$BLUP_omega + null$X %*% fit$BLUP_beta)
  pi <- 1 / (1 + exp(-omega))
  score <- t(x) %*% (null$y - pi)
  v <- t(x) %*% fit$P %*% x
  stat <- tryCatch(
    as.numeric(t(score) %*% solve(v) %*% score),
    error = function(e) NA_real_
  )
  if (!is.finite(stat)) {
    return(NA_real_)
  }
  stats::pchisq(stat, df = ncol(x), lower.tail = FALSE)
}

.haplotype_dummies <- function(hap) {
  hh <- factor(hap)
  if (nlevels(hh) < 2L) {
    return(NULL)
  }
  stats::model.matrix(~ hh)[, -1L, drop = FALSE]
}
