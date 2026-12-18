# The information rule for the effective lag: deltol, tsfit(trunc =).

# Brute-force discarded information from the partial autocorrelations alpha_1..alpha_N: delta_K for K = 0..N.
bf_delta <- function(alpha) c(rev(cumsum(rev(-log1p(-alpha^2) / 2))), 0)

test_that("delta_K equals the brute-force sum over 5000 lags", {
  shapes <- list(
    fast = function(L) tscop:::arma_pacf(0.95, -0.587, L),
    slow = function(L) tscop:::arma_pacf(0.95, -0.85, L),
    seasonal = function(L) tscop:::arma_pacf(c(0.3, rep(0, 10), 0.5, -0.15), numeric(0), L),
    afc = function(L) tscop:::afc_pacf(c(0.9, 0.5), c(0.6, 0.4), L)
  )
  for (nm in names(shapes)) {
    full <- bf_delta(shapes[[nm]](5000L))
    for (L in c(50L, 100L, 200L)) {
      d <- tscop:::dv_delta_k(shapes[[nm]](L))
      expect_length(d, L + 1L)
      # exact to 1e-8 where the remainder beyond L is negligible; the extrapolated remainder at L = 50 is good to 1%
      expect_equal(d[1:11], full[1:11], tolerance = if (L == 50L) 1e-2 else 1e-8, info = paste(nm, L))
    }
  }
  # polynomial decay: alpha_k = d / k, extrapolated remainder within a few per cent at L = 100 for K = 10
  alpha <- 0.2 / (1:5000)
  exact <- bf_delta(alpha)
  expect_equal(tscop:::dv_delta_k(alpha[1:100])[11], exact[11], tolerance = 0.03)
})

test_that("the engine's lag is the smallest K with delta_K below deltol", {
  for (ma in c(-0.587, -0.85)) {
    full <- bf_delta(tscop:::arma_pacf(0.95, ma, 5000L))
    for (dt in c(1e-3, 1e-4, 1e-5, 1e-6)) {
      K <- tscop:::dv_effective_lag(0.95, ma, deltol = dt)
      expect_equal(K$K, max(1L, which(full < dt)[1] - 1L))
      expect_equal(K$limit, "tol")
    }
  }
})

test_that("a smaller deltol gives a lag at least as long; floor and cap apply", {
  kp <- armacop(ar = 0.9, ma = -0.5)
  dts <- c(1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8)
  Ks <- vapply(dts, function(d) sdvinecop(kp, pairs = list(pc("clayton")), deltol = d)@K, 1L)
  expect_true(all(diff(Ks) >= 0))
  expect_gt(Ks[6], Ks[1])
  # floor at the number of explicit pair copulas
  prs <- rep(list(pc("clayton")), 6)
  m <- sdvinecop(kp, pairs = prs, deltol = 1)
  expect_equal(m@K, 6L)
  expect_equal(m@Klimit, "floor")
  # cap by maxlag
  m <- sdvinecop(kp, pairs = list(pc("clayton")), deltol = 1e-12, maxlag = 7)
  expect_equal(m@K, 7L)
  expect_equal(m@Klimit, "maxlag")
  # deltol is a positive number
  expect_error(sdvinecop(kp, pairs = list(pc("clayton")), deltol = 0), "deltol")
  expect_error(sdvinecop(kp, pairs = list(pc("clayton")), deltol = -1), "deltol")
  expect_error(sdvinecop(kp, pairs = list(pc("clayton")), deltol = c(1, 2)), "deltol")
  expect_true(is.na(sdvinecop(kp, pairs = list(pc("clayton")))@deltol))
})

test_that("a pure AR kpacf has K = max(p, K0, 1) whatever deltol", {
  for (dt in c(1, 1e-2, 1e-6, 1e-12)) {
    m <- sdvinecop(armacop(ar = c(0.5, 0.2, 0.1)), pairs = list(pc("gumbel")), deltol = dt)
    expect_equal(m@K, 3L)
    expect_equal(m@Klimit, "ar")
    m <- sdvinecop(armacop(ar = 0.5), pairs = rep(list(pc("gumbel")), 4), deltol = dt)
    expect_equal(m@K, 4L)
  }
  expect_equal(sdvinecop(armacop(ar = 0.5), pairs = list(pc("gumbel")), deltol = 1e-6)@K,
               sdvinecop(armacop(ar = 0.5), pairs = list(pc("gumbel")))@K)
})

test_that("the lags of the reference simulations are reproduced", {
  n <- 2000
  fast <- vapply(c(1, 0.1, 0.01), function(cc) {
    sdvinecop(armacop(ar = 0.95, ma = -0.587), pairs = list(pc("clayton")), deltol = cc / n)@K }, 1L)
  slow <- vapply(c(1, 0.1, 0.01), function(cc) {
    sdvinecop(armacop(ar = 0.95, ma = -0.85), pairs = list(pc("clayton")), deltol = cc / n)@K }, 1L)
  expect_equal(fast, c(6L, 8L, 11L))
  expect_equal(slow, c(14L, 21L, 28L))
})

test_that("long memory: alpha_k = d / k gives K near d^2 n / (2c) without stopping early", {
  for (d in c(0.2, 0.35)) {
    for (n in c(500, 2000)) {
      for (cc in c(1, 0.1)) {
        k <- 1:4e6
        exact <- bf_delta(d / k)
        Kex <- which(exact < cc / n)[1] - 1L
        got <- tscop:::dv_effective_lag_blocks(function(L) d / seq_len(L), 0L, deltol = cc / n)
        expect_lte(abs(got$K - Kex), 3, label = sprintf("d=%g n=%g c=%g", d, n, cc))
        expect_lte(abs(got$K - d^2 * n / (2 * cc)), 0.05 * d^2 * n / (2 * cc) + 3)
        expect_equal(got$limit, "tol")
      }
    }
  }
  # a real long-memory kpacf: a near-unit-root factor structure
  K1 <- sdvinecop(arfactcop(lambda = 0.999, w = 0.3), pairs = list(pc("gumbel")), deltol = 1e-4)@K
  K2 <- sdvinecop(arfactcop(lambda = 0.999, w = 0.3), pairs = list(pc("gumbel")), deltol = 1e-6)@K
  expect_gt(K2, K1)
})

test_that("with a small cap the hard cap warns, as for tautol", {
  expect_warning(tscop:::dv_effective_lag_blocks(function(L) 0.3 / seq_len(L)^0.55, 0L, deltol = 1e-9, cap = 200L),
                 "deltol")
})

test_that("tsfit(trunc = c) is deltol = c / n", {
  skip_on_cran()
  set.seed(31)
  truth <- sdvinecop(armacop(ar = 0.9, ma = -0.5), pairs = list(pc("clayton")))
  n <- 500
  u <- tssim(truth, n)
  m <- sdvinecop(armacop(order = c(1, 1)), pairs = list(pc("clayton")))
  f <- tsfit(u, m, pseudo = FALSE, trunc = 0.1)
  expect_equal(f@model@deltol, 0.1 / n)
  expect_equal(f@model@Klimit, "tol")
  # the stored lag is the rule at the estimated parameters
  rule <- sdvinecop(f@model@kpacf, pairs = f@model@pairs, deltol = 0.1 / n)
  # (K never decreases within a fit: it can exceed the rule at the optimum when the log-likelihood change is not negligible)
  expect_gte(f@model@K, rule@K)
  expect_lte(f@model@K - rule@K, 2L)
  expect_lte(f@nrefit, 3L)
  # the same K as a model with deltol = c / n fitted without trunc
  g <- tsfit(u, sdvinecop(armacop(order = c(1, 1)), pairs = list(pc("clayton")), deltol = 0.1 / n), pseudo = FALSE)
  expect_equal(g@model@K, f@model@K)
  expect_equal(unname(coef(g)), unname(coef(f)), tolerance = 1e-8)
  # without trunc nothing changes: the tautol rule, deltol unset
  h0 <- tsfit(u, m, pseudo = FALSE)
  h1 <- tsfit(u, m, pseudo = FALSE, trunc = NULL)
  expect_true(is.na(h0@model@deltol))
  expect_equal(h0@model@K, h1@model@K)
  expect_equal(coef(h0), coef(h1))
  expect_gt(h0@model@K, f@model@K)
  # a refit keeps the stored absolute deltol unless trunc is passed again
  u2 <- u[1:250]
  f2 <- tsfit(u2, f@model, pseudo = FALSE)
  expect_equal(f2@model@deltol, 0.1 / n)
  f3 <- tsfit(u2, f@model, pseudo = FALSE, trunc = 0.1)
  expect_equal(f3@model@deltol, 0.1 / 250)
  # bad values
  expect_error(tsfit(u, m, pseudo = FALSE, trunc = -1), "trunc")
  expect_error(tsfit(u, m, pseudo = FALSE, trunc = c(1, 2)), "trunc")
})

test_that("show reports the deltol rule", {
  m <- sdvinecop(armacop(ar = 0.95, ma = -0.587), pairs = list(pc("clayton")), deltol = 2e-4)
  out <- capture.output(show(m))
  expect_true(any(grepl("effective lag K = 7 \\(deltol = 2e-04, delta_K = 0.00013\\)", out)))
  out0 <- capture.output(show(sdvinecop(armacop(ar = 0.95, ma = -0.587), pairs = list(pc("clayton")))))
  expect_true(any(grepl("tautol = 0.0001", out0)))
})

test_that("autodvinecop forwards deltol and trunc; its search is unchanged", {
  skip_on_cran()
  set.seed(32)
  truth <- sdvinecop(armacop(ar = 0.9, ma = -0.5), pairs = list(pc("clayton")))
  n <- 400
  u <- tssim(truth, n)
  g <- tsfit(u, armacop(order = c(1, 1)), pseudo = FALSE)
  a0 <- autodvinecop(u, g, nreplace = 2, pseudo = FALSE, verbose = FALSE)
  a1 <- autodvinecop(u, g, nreplace = 2, pseudo = FALSE, trunc = 0.1, verbose = FALSE)
  a2 <- autodvinecop(u, g, nreplace = 2, pseudo = FALSE, deltol = 5e-4, verbose = FALSE)
  expect_equal(a1@model@deltol, 0.1 / n)
  expect_equal(a2@model@deltol, 5e-4)
  expect_true(is.na(a0@model@deltol))
  expect_lt(a1@model@K, a0@model@K)
  expect_equal(vapply(a1@model@pairs, function(p) paste(p@family, p@pos, p@neg), ""),
               vapply(a0@model@pairs, function(p) paste(p@family, p@pos, p@neg), ""))
})
