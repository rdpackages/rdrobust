## Fuzzy RD contracts.

test_that("perfect compliance reproduces the sharp estimate", {
  fx <- make_rd_fixture(n = 1000)
  d <- as.numeric(fx$x >= fx$c)
  sharp <- rdrobust(y = fx$y, x = fx$x, h = 0.3)
  fuzzy <- suppressWarnings(
    rdrobust(y = fx$y, x = fx$x, fuzzy = d, h = 0.3)
  )
  expect_equal(unname(fuzzy$coef[1]), unname(sharp$coef[1]), tolerance = 1e-8)
})

test_that("the fuzzy estimate scales inversely with the first stage", {
  fz <- make_fuzzy_fixture(n = 1000)
  est <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, h = 0.3)
  first <- rdrobust(y = fz$d, x = fz$x, h = 0.3)
  reduced <- rdrobust(y = fz$y, x = fz$x, h = 0.3)
  expect_equal(unname(est$coef[1]),
               unname(reduced$coef[1]) / unname(first$coef[1]),
               tolerance = 1e-8)
})

test_that("the fuzzy model is labelled and runs with covariates and clusters", {
  fz <- make_fuzzy_fixture(n = 1000)
  est <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, h = 0.3)
  expect_true(grepl("Fuzzy", est$rdmodel))

  Z <- matrix(rnorm(fz$n), ncol = 1)
  with_covs <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, covs = Z, h = 0.3)
  expect_true(all(is.finite(with_covs$se)))

  cl <- rep_len(seq_len(30), fz$n)
  with_cl <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, cluster = cl,
                      vce = "cr1", h = 0.3)
  expect_true(all(is.finite(with_cl$se)))
})

test_that("fuzzy bandwidth selection runs for both sharpbw settings at c = 0", {
  fz <- make_fuzzy_fixture(n = 1000)
  a <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, sharpbw = FALSE)
  b <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, sharpbw = TRUE)
  expect_true(all(is.finite(a$bws)))
  expect_true(all(is.finite(b$bws)))
  expect_false(isTRUE(all.equal(unname(a$bws[1, 1]), unname(b$bws[1, 1]))))
})

test_that("fuzzy kink RD runs at deriv = 1", {
  fz <- make_fuzzy_fixture(n = 1000)
  est <- rdrobust(y = fz$y, x = fz$x, fuzzy = fz$d, deriv = 1, p = 2, h = 0.4)
  expect_true(is.finite(est$coef[1]))
  expect_true(grepl("Kink", est$rdmodel))
})

test_that("scalepar scales fuzzy RD estimates and standard errors linearly", {
  set.seed(2026)
  n <- 600
  x <- runif(n, -1, 1)
  z <- rnorm(n)
  u <- rnorm(n)
  d_lat <- 0.2 + 0.6 * (x >= 0) + 0.3 * z + 0.4 * u + rnorm(n, 0, 0.2)
  d <- as.numeric(d_lat > 0.5)
  y <- 2 * d + 0.5 * x + 0.4 * z + u + rnorm(n, 0, 0.5)
  cl <- rep_len(seq_len(30), n)

  cases <- list(
    no_covs = list(covs = NULL, cluster = NULL, vce = "nn"),
    covs    = list(covs = z,    cluster = NULL, vce = "nn"),
    cluster = list(covs = z,    cluster = cl,   vce = "cr1")
  )

  for (nm in names(cases)) {
    cfg <- cases[[nm]]
    base <- rdrobust(y = y, x = x, fuzzy = d, covs = cfg$covs,
                     cluster = cfg$cluster, vce = cfg$vce, h = 0.4, b = 0.6)
    for (s in c(-1, 2)) {
      scaled <- rdrobust(y = y, x = x, fuzzy = d, covs = cfg$covs,
                         cluster = cfg$cluster, vce = cfg$vce,
                         h = 0.4, b = 0.6, scalepar = s)
      direct <- rdrobust(y = s * y, x = x, fuzzy = d, covs = cfg$covs,
                         cluster = cfg$cluster, vce = cfg$vce,
                         h = 0.4, b = 0.6, scalepar = 1)
      expect_equal(unname(scaled$coef), s * unname(base$coef),
                   tolerance = 1e-10,
                   label = sprintf("%s scalepar=%g coef", nm, s))
      expect_equal(unname(scaled$se), abs(s) * unname(base$se),
                   tolerance = 1e-10,
                   label = sprintf("%s scalepar=%g se", nm, s))
      expect_equal(unname(scaled$se), unname(direct$se),
                   tolerance = 1e-10,
                   label = sprintf("%s scalepar=%g vs s*y se", nm, s))
      expect_equal(unname(scaled$pv), unname(direct$pv),
                   tolerance = 1e-10,
                   label = sprintf("%s scalepar=%g vs s*y pv", nm, s))
    }
  }
})
