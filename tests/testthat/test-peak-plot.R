test_that("genome coords mark the gap between chromosomes", {
  df <- data.frame(
    Chr = factor(c("1", "1", "2", "2", "3", "3"), levels = c("1", "2", "3")),
    Pos = c(0, 100, 10, 60, 0, 200),
    stringsAsFactors = FALSE
  )
  coords <- lazyGas:::.genome_plot_coords(df, chr_levels = c("1", "2", "3"))
  # chr1 W=100, gap=1, midpoint 100.5; chr2 starts at 101, W=50, gap=0.5
  expect_equal(coords$boundaries, c(100.5, 101 + 50 + 0.25))
  expect_equal(unname(coords$breaks), c(50, 101 + 25, 101 + 50.5 + 100))
})

test_that("peak plot draws a white rule between chromosomes", {
  peakcall <- data.frame(
    peak_variant_ID = c(1, 1, 2),
    variant_ID = c(1, 3, 2),
    Chr = c("1", "1", "2"),
    Pos = c(10, 40, 20),
    negLog10P = c(5, 2, 4),
    peak_ID = c(1, 1, 2),
    stringsAsFactors = FALSE
  )
  chr_min <- c("1" = 0, "2" = 0, "3" = 0)
  chr_max <- c("1" = 100, "2" = 80, "3" = 50)
  p <- suppressWarnings(lazyGas:::.peak_draw(
    peakcall = peakcall,
    chr = NULL,
    start = NULL,
    end = NULL,
    chr_min = chr_min,
    chr_max = chr_max,
    chr_lev = c("1", "2", "3")
  ))
  vline <- Filter(function(layer) inherits(layer$geom, "GeomVline"), p$layers)
  expect_length(vline, 1L)
  expect_equal(vline[[1]]$aes_params$colour, "white")
  expect_equal(nrow(vline[[1]]$data), 2L)

  p_one <- suppressWarnings(lazyGas:::.peak_draw(
    peakcall = peakcall,
    chr = "1",
    start = NULL,
    end = NULL,
    chr_min = chr_min,
    chr_max = chr_max,
    chr_lev = c("1", "2", "3")
  ))
  vline_one <- Filter(function(layer) inherits(layer$geom, "GeomVline"), p_one$layers)
  expect_length(vline_one, 0L)
})
