## Weight handling contracts.

test_that("unit weights reproduce the unweighted fit exactly", {
  fx <- make_rd_fixture(n = 1000)
  w1 <- rep(1, fx$n)

  expect_equal(rd_key(rdrobust(y = fx$y, x = fx$x, weights = w1)),
               rd_key(rdrobust(y = fx$y, x = fx$x)), tolerance = 1e-12)

  expect_equal(rd_key(rdrobust(y = fx$y, x = fx$x, covs = fx$Z, weights = w1)),
               rd_key(rdrobust(y = fx$y, x = fx$x, covs = fx$Z)),
               tolerance = 1e-12)
})

test_that("a constant weight cancels out of the estimate", {
  fx <- make_rd_fixture(n = 1000)
  expect_equal(rd_key(rdrobust(y = fx$y, x = fx$x, weights = rep(2, fx$n))),
               rd_key(rdrobust(y = fx$y, x = fx$x)), tolerance = 1e-9)
})

test_that("weights reach the point estimate through the kernel weights", {
  fx <- make_rd_fixture(n = 1000)
  h <- 0.3
  est <- rdrobust(y = fx$y, x = fx$x, h = h, weights = fx$weights)

  ## Oracle: user weights multiply the kernel weights.
  side <- function(s) {
    sub <- if (s == "r") fx$x >= fx$c else fx$x < fx$c
    xx <- fx$x[sub] - fx$c
    w <- rd_w_fun(xx / h, "tri") * fx$weights[sub]
    keep <- w > 0
    X <- cbind(1, xx[keep])
    beta <- solve(crossprod(X * sqrt(w[keep])),
                  crossprod(X * w[keep], fx$y[sub][keep]))
    beta[1]
  }
  expect_equal(unname(est$coef[1]), side("r") - side("l"), tolerance = 1e-9)
})

test_that("weights change the selected bandwidth", {
  fx <- make_rd_fixture(n = 1000)
  hw <- rdbwselect(y = fx$y, x = fx$x, weights = fx$weights)$bws[1, 1]
  h0 <- rdbwselect(y = fx$y, x = fx$x)$bws[1, 1]
  expect_false(isTRUE(all.equal(hw, h0)))
})

test_that("zero weights drop observations from the fit", {
  fx <- make_rd_fixture(n = 1000)
  w <- rep(1, fx$n)
  drop <- fx$x > 0.1 & fx$x < 0.2
  w[drop] <- 0

  expect_equal(rd_key(rdrobust(y = fx$y, x = fx$x, h = 0.3, weights = w)),
               rd_key(rdrobust(y = fx$y[!drop], x = fx$x[!drop], h = 0.3)),
               tolerance = 1e-9)
})

test_that("zero weights are excluded before pilot bandwidths and sample counts (#33)", {
  set.seed(6)
  x <- round(runif(500, -1, 1) / 0.05) * 0.05
  y <- x + 2 * x^2 + 0.5 * (x >= 0) + rnorm(500, sd = 0.5)
  w <- as.numeric(runif(500) > 0.6)
  keep <- w > 0

  expect_warning(fit <- rdrobust(y, x, weights = w), "Mass points detected")
  expect_warning(ref <- rdrobust(y[keep], x[keep]), "Mass points detected")
  expect_equal(fit$bws, ref$bws, tolerance = 1e-10)
  expect_equal(fit$coef, ref$coef, tolerance = 1e-10)
  expect_equal(fit$se, ref$se, tolerance = 1e-10)
  expect_equal(fit$N, ref$N)
  expect_equal(fit$M, ref$M)

  expect_warning(bw <- rdbwselect(y, x, weights = w, all = TRUE), "Mass points detected")
  expect_warning(ref_bw <- rdbwselect(y[keep], x[keep], all = TRUE), "Mass points detected")
  expect_equal(bw$bws, ref_bw$bws, tolerance = 1e-10)
  expect_equal(bw$N, ref_bw$N)
  expect_equal(bw$M, ref_bw$M)
})

test_that("positive weights survive subsetting and zero-weight rows do not affect HC1", {
  fx <- make_rd_fixture(n = 1000)
  w <- fx$weights
  w[abs(fx$x) > 0.7] <- 0
  sub <- seq_len(fx$n) %% 5 != 0
  keep <- sub & w > 0
  for (f in list(rdrobust, rdbwselect)) {
    fit <- f(fx$y, fx$x, weights = w, subset = sub, vce = "hc1")
    ref <- f(fx$y[keep], fx$x[keep], weights = w[keep], vce = "hc1")
    expect_equal(fit$bws, ref$bws, tolerance = 1e-10)
    expect_equal(fit$M, ref$M)
    expect_error(f(fx$y, fx$x, weights = w, subset = w == 0), "at least one positive")
  }
})
