## rdplot() structural contracts. hide = TRUE keeps the test suite headless.

test_that("rdplot returns the documented structure", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, hide = TRUE)
  expect_s3_class(pl, "rdplot")
  expect_true(!is.null(pl$vars_bins))
  expect_true(!is.null(pl$vars_poly))
  expect_true(!is.null(pl$J))
})

test_that("nbins is honoured on both sides", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, nbins = c(12, 15), hide = TRUE)
  expect_equal(unname(pl$J), c(12, 15))
})

test_that("every bin mean lies inside the range of its own observations", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, nbins = c(10, 10), hide = TRUE)
  vb <- pl$vars_bins
  expect_true(all(vb$rdplot_mean_y >= vb$rdplot_min_y - 1e-10, na.rm = TRUE))
  expect_true(all(vb$rdplot_mean_y <= vb$rdplot_max_y + 1e-10, na.rm = TRUE))
  expect_true(all(vb$rdplot_mean_x >= vb$rdplot_min_x - 1e-10, na.rm = TRUE))
  expect_true(all(vb$rdplot_mean_x <= vb$rdplot_max_x + 1e-10, na.rm = TRUE))
})

test_that("bin observation counts account for every observation", {
  ## rdplot bins the full support: unlike rdrobust, h controls the polynomial
  ## fit, not which observations are binned.
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, nbins = c(10, 10), hide = TRUE)
  expect_equal(sum(pl$vars_bins$rdplot_N, na.rm = TRUE), fx$n)

  n_left <- sum(fx$x < fx$c)
  left_bins <- pl$vars_bins$rdplot_mean_x < fx$c
  expect_equal(sum(pl$vars_bins$rdplot_N[left_bins], na.rm = TRUE), n_left)
})

test_that("the documented binselect methods all run", {
  fx <- make_rd_fixture(n = 800)
  for (bs in c("es", "espr", "esmv", "esmvpr",
               "qs", "qspr", "qsmv", "qsmvpr")) {
    pl <- rdplot(y = fx$y, x = fx$x, binselect = bs, hide = TRUE)
    expect_true(all(pl$J > 0), label = bs)
  }
})

test_that("quantile-spaced bins hold roughly equal counts", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, binselect = "qs", nbins = c(10, 10),
               hide = TRUE)
  n_per_bin <- pl$vars_bins$rdplot_N
  n_per_bin <- n_per_bin[!is.na(n_per_bin) & n_per_bin > 0]
  expect_lt(max(n_per_bin) / min(n_per_bin), 2)
})

test_that("the polynomial fit is evaluated on both sides of the cutoff", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, p = 4, hide = TRUE)
  vp <- pl$vars_poly
  expect_true(any(vp$rdplot_x < fx$c))
  expect_true(any(vp$rdplot_x >= fx$c))
  expect_true(all(is.finite(vp$rdplot_y)))
})

test_that("the confidence-interval columns appear when ci is requested", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, ci = 95, hide = TRUE)
  expect_true(!is.null(pl$vars_bins$rdplot_ci_l))
  expect_true(!is.null(pl$vars_bins$rdplot_ci_r))
  ok <- !is.na(pl$vars_bins$rdplot_ci_l)
  expect_true(all(pl$vars_bins$rdplot_ci_l[ok] <=
                  pl$vars_bins$rdplot_ci_r[ok]))
})

test_that("rdplot respects subset=", {
  fx <- make_rd_fixture(n = 800)
  s <- fx$x > -0.7
  a <- rdplot(y = fx$y, x = fx$x, subset = s, nbins = c(8, 8), hide = TRUE)
  b <- rdplot(y = fx$y[s], x = fx$x[s], nbins = c(8, 8), hide = TRUE)
  expect_equal(a$vars_bins$rdplot_mean_y, b$vars_bins$rdplot_mean_y,
               tolerance = 1e-10)
})

test_that("bin edges stay attached to their own bin when a side has holes", {
  ## The left support has a gap in [-0.55, -0.25], so several evenly-spaced
  ## left bins come out empty while the right side is fully occupied. Empty
  ## bins are dropped from vars_bins, and the surviving rows must keep the
  ## edges of the bins they were actually computed from.
  set.seed(20260813)
  x <- c(runif(200, -1, -0.55), runif(200, -0.25, 0), runif(400, 0, 1))
  y <- 3 + 2 * x + 4 * (x >= 0) + rnorm(length(x), sd = 0.3)

  pl <- rdplot(y = y, x = x, nbins = c(12, 12), binselect = "es", hide = TRUE)
  vb <- pl$vars_bins

  ## The gap must actually have emptied some left bins, or the test is vacuous.
  expect_lt(sum(vb$rdplot_mean_x < 0), pl$J[1])

  ## Each bin's mean falls inside that bin, and the reported edges bracket the
  ## midpoint that rdplot computed independently.
  expect_true(all(vb$rdplot_mean_x >= vb$rdplot_min_bin))
  expect_true(all(vb$rdplot_mean_x <= vb$rdplot_max_bin))
  expect_equal((vb$rdplot_min_bin + vb$rdplot_max_bin) / 2,
               vb$rdplot_mean_bin, tolerance = 1e-12)
})

test_that("rdplot with covariates supports one bin per side", {
  fx <- make_rd_fixture(n = 800)
  pl <- rdplot(y = fx$y, x = fx$x, covs = fx$Z, nbins = 1, hide = TRUE)
  expected <- c(mean(fx$y[fx$x < 0]), mean(fx$y[fx$x >= 0]))
  expect_equal(pl$vars_bins$rdplot_mean_y, expected)
})

test_that("a single bin on either side preserves adjusted curves and bin means", {
  fx <- make_rd_fixture(n = 800)
  ref <- rdplot(fx$y, fx$x, covs = fx$Z, nbins = 5, hide = TRUE)
  for (bins in list(c(1, 5), c(5, 1))) {
    adj <- rdplot(fx$y, fx$x, covs = fx$Z, nbins = bins, hide = TRUE)
    raw <- rdplot(fx$y, fx$x, nbins = bins, hide = TRUE)
    expect_equal(adj$vars_bins$rdplot_mean_y, raw$vars_bins$rdplot_mean_y)
    expect_equal(adj$vars_poly, ref$vars_poly)
  }
})

test_that("evenly spaced bins keep the largest score in the last bin", {
  ## In floating point, 6 * (0.9 / 6) is smaller than 0.9.
  x <- c(-50:-1, 0:45) / 50
  for (nbins in c(3, 5, 6, 10, 12, 20)) {
    pl <- rdplot(y = x + x^2, x = x, nbins = nbins, hide = TRUE)
    vb <- pl$vars_bins
    expect_false(anyNA(vb$rdplot_mean_bin))
    expect_equal(max(vb$rdplot_max_bin), 0.9)
    expect_equal(nrow(vb), 2 * nbins)
  }
})

test_that("no bin loses its midpoint with quantile-spaced bins or a fraction of a bin", {
  ## In floating point, 49 * (1/49) is smaller than 1.
  fx <- make_rd_fixture(n = 800)
  for (o in list(list(binselect = "qs", nbins = 49), list(nbins = 7.5),
                 list(scale = 0.9), list(scale = 0.9, binselect = "qsmv"))) {
    pl <- do.call(rdplot, c(list(y = fx$y, x = fx$x, hide = TRUE), o))
    expect_false(anyNA(pl$vars_bins$rdplot_mean_bin))
    expect_equal(nrow(pl$vars_bins), sum(pl$J))
  }
})

test_that("the number of bins does not depend on where the scores are", {
  ## Bins on the Senate data from 100-digit arithmetic.
  exact <- list(es = c(8, 9), esmvpr = c(21, 36), qs = c(21, 16), qsmvpr = c(29, 50))
  data(rdrobust_RDsenate, envir = environment())
  y <- rdrobust_RDsenate$vote
  x <- rdrobust_RDsenate$margin
  for (b in names(exact)) {
    bins <- function(x, c) rdplot(y, x, c = c, p = 1, binselect = b, hide = TRUE)$J
    expect_equal(bins(x, 0), exact[[b]])
    expect_equal(bins(x + 5000, 5000), exact[[b]])
    ## Quantile-spaced bins do not use the distance from the scores to the cutoff.
    if (b %in% c("qs", "qsmvpr")) expect_equal(bins(x + 5000*(x >= 0), 5000), exact[[b]])
  }
})
