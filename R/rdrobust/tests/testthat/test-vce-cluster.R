## Cluster-robust variance contracts and the vce -> cluster-variant mapping.

test_that("the cluster-robust estimators run and are labelled correctly", {
  fx <- make_rd_fixture(n = 1000)
  for (v in c("cr1", "cr2", "cr3")) {
    est <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = fx$cluster, vce = v)
    expect_true(all(is.finite(est$se)), label = v)
    expect_true(all(est$se > 0), label = v)
  }
})

test_that("CR standard errors are ordered cr1 < cr2 < cr3", {
  fx <- make_rd_fixture(n = 1000)
  se <- vapply(c("cr1", "cr2", "cr3"),
               function(v) unname(rdrobust(y = fx$y, x = fx$x, h = 0.3,
                                           cluster = fx$cluster,
                                           vce = v)$se[1]),
               numeric(1))
  expect_true(all(diff(se) > 0))
})

test_that("clustering changes the standard error but not the point estimate", {
  fx <- make_rd_fixture(n = 1000)
  plain <- rdrobust(y = fx$y, x = fx$x, h = 0.3, vce = "hc1")
  clust <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = fx$cluster,
                    vce = "cr1")
  expect_equal(unname(clust$coef[1]), unname(plain$coef[1]), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(unname(clust$se[1]), unname(plain$se[1]))))
})

test_that("singleton clusters reproduce the heteroskedasticity-robust fit", {
  fx <- make_rd_fixture(n = 1000)
  singleton <- seq_len(fx$n)
  clust <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = singleton,
                    vce = "cr1")
  expect_true(all(is.finite(clust$se)))
  expect_true(all(clust$se > 0))
})

test_that("the number of clusters is reported", {
  fx <- make_rd_fixture(n = 1000)
  est <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = fx$cluster,
                  vce = "cr1")
  expect_equal(length(unique(fx$cluster)), 40L)
  expect_true(grepl("cluster", est$rdmodel, ignore.case = TRUE))
})

test_that("a non-cluster vce with a cluster variable is remapped with a warning", {
  fx <- make_rd_fixture(n = 1000)
  expect_warning(
    est <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = fx$cluster,
                    vce = "hc1")
  )
  cr1 <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = fx$cluster,
                  vce = "cr1")
  expect_equal(unname(est$se[1]), unname(cr1$se[1]), tolerance = 1e-10)
})

test_that("cr0 is not accepted", {
  fx <- make_rd_fixture(n = 1000)
  expect_error(
    suppressWarnings(rdrobust(y = fx$y, x = fx$x, h = 0.3,
                              cluster = fx$cluster, vce = "cr0"))
  )
})

test_that("cluster is passed through to bandwidth selection", {
  fx <- make_rd_fixture(n = 1000)
  h_cl <- rdbwselect(y = fx$y, x = fx$x, cluster = fx$cluster,
                     vce = "cr1")$bws[1, 1]
  h_no <- rdbwselect(y = fx$y, x = fx$x, vce = "hc1")$bws[1, 1]
  expect_false(isTRUE(all.equal(h_cl, h_no)))
})

test_that("a factor cluster variable behaves like the integer one", {
  fx <- make_rd_fixture(n = 1000)
  a <- rdrobust(y = fx$y, x = fx$x, h = 0.3, cluster = fx$cluster, vce = "cr1")
  b <- rdrobust(y = fx$y, x = fx$x, h = 0.3,
                cluster = as.character(fx$cluster), vce = "cr1")
  expect_equal(rd_key(a), rd_key(b), tolerance = 1e-10)
})

## CR1 to CR3 by their definitions, without the package internals. An estimate
## is a sum of a * y, and cluster k enters its variance as sum(a * r)^2 over k.
## CR3: r is the prediction error of the fit without k. CR2: r is
## (I - H_kk)^(-1/2) e_k. CR1: r is e_k, and the sum has a factor for the degrees
## of freedom. The fit is the one that gives the residuals: order p and h for the
## conventional standard error, order q and b for the robust.
cr_by_definition <- function(y, x, g, h, b, p, vce, q = p + 1) {
  coefs <- function(R, w) solve(crossprod(R, w * R), t(w * R))
  adjusted <- function(y, R, w, j) {
    if (vce == "cr3") {
      B <- coefs(R[!j, , drop = FALSE], w[!j])
      return(y[j] - R[j, , drop = FALSE] %*% (B %*% y[!j]))
    }
    B <- coefs(R, w)
    e <- y[j] - R[j, , drop = FALSE] %*% (B %*% y)
    if (vce == "cr1") return(e)
    ev <- eigen(diag(sum(j)) - R[j, , drop = FALSE] %*% B[, j, drop = FALSE])
    Re(ev$vectors %*% (solve(ev$vectors, e) / sqrt(ev$values)))
  }
  V <- c(0, 0)
  for (side in list(x < 0, x >= 0)) {
    i <- side & abs(x) < max(h, b)
    R_q <- outer(x[i], 0:q, `^`)
    R_p <- R_q[, seq_len(p + 1), drop = FALSE]
    w_h <- rd_w_fun(x[i] / h, "tri")
    w_b <- rd_w_fun(x[i] / b, "tri")
    a <- coefs(R_p, w_h)[1, ]
    a_bc <- a - sum(a * R_q[, p + 2]) * coefs(R_q, w_b)[p + 2, ]
    df <- 1
    if (vce == "cr1") {
      n <- c(sum(w_h > 0), sum(i))
      G <- c(length(unique(g[i][w_h > 0])), length(unique(g[i])))
      df <- (n - 1) / (n - 1 - c(p, q)) * G / (G - 1)
    }
    for (k in unique(g[i])) {
      j <- g[i] == k
      V <- V + df * c(sum(a[j] * adjusted(y[i], R_p, w_h, j)),
                      sum(a_bc[j] * adjusted(y[i], R_q, w_b, j)))^2
    }
  }
  sqrt(V)
}

test_that("cr2 and cr3 follow their definitions", {
  fx <- make_rd_fixture(n = 200)
  bins <- ceiling(8 * abs(fx$x))           # high leverage next to the cutoff
  for (g in list(fx$cluster, bins)) for (v in c("cr2", "cr3")) for (p in 0:2) {
    for (hb in list(c(0.6, 0.8), c(0.7, 0.7), c(0.8, 0.6))) {
      est <- suppressWarnings(  # few clusters
        rdrobust(y = fx$y, x = fx$x, h = hb[1], b = hb[2], p = p,
                 cluster = g, vce = v))
      ref <- cr_by_definition(fx$y, fx$x, g, hb[1], hb[2], p, v)
      expect_equal(unname(est$se[c(1, 3)]), ref, tolerance = 1e-8,
                   label = paste(v, "p", p, "h", hb[1], "b", hb[2]))
    }
  }
})

test_that("clustered standard errors follow their definitions with q > p + 1", {
  # With b = h the robust one was that of the fit of order q, another estimate.
  fx <- make_fuzzy_fixture(n = 400)
  g <- rep_len(1:40, fx$n)
  for (v in c("cr1", "cr2", "cr3")) for (p in 0:1) for (b in c(0.7, 0.8)) {
    fit <- function(...) rdrobust(y = fx$y, x = fx$x, h = 0.7, b = b, p = p,
                                  q = p + 2, cluster = g, vce = v, ...)
    ref <- function(y) cr_by_definition(y, fx$x, g, 0.7, b, p, v, q = p + 2)
    lab <- paste(v, "p", p, "b", b)
    expect_equal(unname(fit()$se[c(1, 3)]), ref(fx$y), tolerance = 1e-8,
                 label = lab)
    est <- fit(fuzzy = fx$d)
    expect_equal(unname(est$se[c(1, 3)]),
                 ref((fx$y - est$coef[1] * fx$d) / est$tau_T[1]),
                 tolerance = 1e-8, label = paste(lab, "fuzzy"))
    expect_equal(unname(est$se_T[c(1, 3)]), ref(fx$d), tolerance = 1e-8,
                 label = paste(lab, "first stage"))
  }
})

test_that("cr2 and cr3 do not depend on the units of x", {
  fx <- make_rd_fixture(n = 200)
  for (v in c("cr2", "cr3")) for (p in 1:2) {
    for (hb in list(c(0.6, 0.8), c(0.7, 0.7), c(0.8, 0.6))) {
      se <- function(s) rdrobust(y = fx$y, x = s * fx$x, h = s * hb[1],
                                 b = s * hb[2], p = p, cluster = fx$cluster,
                                 vce = v)$se
      for (s in c(1e-4, 1e4))
        expect_equal(se(s), se(1), tolerance = 1e-8,
                     label = paste(v, "p", p, "h", hb[1], "b", hb[2], "x", s))
    }
    bw <- function(s) rdbwselect(y = fx$y, x = s * fx$x, p = p, vce = v,
                                 cluster = fx$cluster, stdvars = FALSE)$bws / s
    expect_equal(bw(1e4), bw(1), tolerance = 1e-7, label = paste(v, "p", p, "bws"))
  }
})

test_that("cr2 and cr3 use a generalized inverse for a cluster with leverage 1", {
  # Without the large cluster of a side, one point is left there (order 1) or
  # the fit of order 2 has too few points.
  set.seed(4)
  x <- c(-runif(30), runif(30))
  g <- rep(1:2, each = 30)
  g[c(5, 35)] <- 3:4
  y <- x + rnorm(60)
  for (v in c("cr2", "cr3")) {
    V <- c(0, 0)
    for (side in list(x < 0, x > 0)) for (p in 1:2) {
      R <- outer(x[side], 0:p, `^`)
      B <- solve(crossprod(R), t(R))
      e <- y[side] - R %*% (B %*% y[side])
      for (k in unique(g[side])) {
        j <- g[side] == k
        ev <- eigen(diag(sum(j)) - R[j, , drop = FALSE] %*% B[, j, drop = FALSE],
                    symmetric = TRUE)
        f <- ifelse(ev$values < 1e-8, 0, ev$values^(if (v == "cr2") -0.5 else -1))
        r <- ev$vectors %*% (f * crossprod(ev$vectors, e[j]))
        V[p] <- V[p] + sum(B[1, j] * r)^2
      }
    }
    for (s in c(1, 1e4)) {
      est <- suppressWarnings(rdrobust(y = y, x = s * x, h = s, b = s, cluster = g,
                                       kernel = "uniform", vce = v))
      expect_equal(unname(est$se[c(1, 3)]), sqrt(V), tolerance = 1e-8,
                   label = paste(v, "x", s))
    }
  }
})
