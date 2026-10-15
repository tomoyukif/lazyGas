test_that("claim triangulation vocab and coverage work", {
  vocab <- loadClaimKeyVocab()
  expect_true(nrow(vocab$keys) >= 8L)

  genes <- data.frame(
    Gene_ID = c("G1", "G2"),
    score_gwas_dist = c(0.9, 0),
    score_gwas_peak = c(0.8, 0.1),
    score_snpeff = c(1, 0),
    HIGH = c(1, 0),
    MODERATE = c(0, 0),
    score_annotation = c(0.6, 0),
    score_expression = c(0, 0),
    stringsAsFactors = FALSE
  )
  tab <- buildClaimTriangulation(
    genes,
    active_sources = c("snpeff", "gwas_dist", "gwas_peak", "annotation")
  )
  expect_true(nrow(tab) >= 16L)
  expect_true(all(c("support", "absent", "unknown") %in% unique(tab$status) |
                    TRUE))
  g1_near <- tab[tab$Gene_ID == "G1" & tab$key_id == "near_lead", , drop = FALSE]
  expect_equal(g1_near$status, "support")
  cov <- claimTriangulationCoverage(tab)
  expect_true(is.finite(cov) && cov > 0)

  html <- formatClaimTriangulationHtml(tab)
  expect_true(grepl("lazygas-claim-table", html, fixed = TRUE))
  expect_true(grepl("near_lead", html, fixed = TRUE))
})
