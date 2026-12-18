# Model-free ktauhat (numeric method), plot.ktauhat and armaorder

# AR(1) with a Clayton pair copula at lag 1
clayton_ar1 <- function() sdvinecop(armacop(ar = 0.6), pairs = list(pc("clayton")))

plot_quiet <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(...)
}

test_that("model-free ktauhat: lag 1 is Kendall's tau of consecutive pairs", {
  set.seed(1)
  u <- tssim(armacop(ar = 0.5), 400)
  r <- ktauhat(u, lagmax = 5)
  n <- length(u)
  expect_equal(r$tau_data[1], cor(u[-1], u[-n], method = "kendall"), tolerance = 1e-12)
  expect_s3_class(r, c("ktauhat", "data.frame"))
  expect_equal(names(r), c("lag", "tau_data", "n"))
  expect_equal(r$n, n - 1:5)
})

test_that("every ktauhat method returns the class ktauhat and still behaves as a data frame", {
  set.seed(2)
  m <- armacop(ar = 0.5, ma = 0.2)
  u <- tssim(m, 300)
  for (r in list(ktauhat(m, u, lagmax = 5), ktauhat(m, u, lagmax = 5, B = 5))) {
    expect_s3_class(r, "ktauhat")
    expect_true(is.data.frame(r))
    expect_equal(r$lag, 1:5)
  }
})

test_that("plot.ktauhat works for each which, for model-free and model-based results", {
  set.seed(3)
  m <- armacop(ar = 0.5)
  u <- tssim(m, 300)
  free <- ktauhat(u, lagmax = 8)
  mb <- ktauhat(m, u, lagmax = 8)
  mbB <- ktauhat(m, u, lagmax = 8, B = 10)
  for (r in list(free, mb, mbB)) {
    for (w in list("kpacf", "kacf", c("kpacf", "kacf"))) {
      out <- plot_quiet(r, which = w)
      expect_equal(names(out)[1:3], c("lag", "kpacf", "kacf"))
    }
    expect_equal(plot_quiet(r, main = "x", col = 2)$lag, 1:8)
  }
  expect_false("kpacf_model" %in% names(plot_quiet(free)))
  expect_true(all(c("kpacf_model", "kacf_model") %in% names(plot_quiet(mb))))
  expect_error(plot_quiet(free, which = "other"))
})

test_that("the kacf of a Gaussian AR(1) copula is arcsin(sin(pi tau1 / 2)^k) * 2 / pi", {
  phi <- 0.7
  m <- armacop(ar = phi)
  set.seed(4)
  u <- tssim(m, 200)
  r <- ktauhat(m, u, lagmax = 10)
  tau1 <- 2 / pi * asin(phi)
  expected <- 2 / pi * asin(sin(pi * tau1 / 2)^(1:10))
  out <- plot_quiet(r, "kacf")
  expect_equal(out$kacf_model, expected, tolerance = 1e-10)
  # the same function applied to the model's kpacf itself
  r$tau_data <- r$tau_model
  expect_equal(plot_quiet(r, "kacf")$kacf, expected, tolerance = 1e-10)
})

test_that("on independent data most of the model-free kpacf lies inside the independence limits", {
  set.seed(5)
  u <- runif(500)
  r <- ktauhat(u, lagmax = 20)
  lim <- 1.96 * 2 / (3 * sqrt(r$n))
  expect_gte(mean(abs(r$tau_data) < lim), 0.9)
})

test_that("the model-free kpacf of an AR(1) with a Clayton copula matches ktauhat of the true model", {
  skip_on_cran()
  m <- clayton_ar1()
  set.seed(6)
  u <- tssim(m, 5000)
  free <- ktauhat(u, lagmax = 5)
  true <- ktauhat(m, u, lagmax = 5)
  # reference simulation (20 series, n = 5000, lags 1 to 5): the largest difference was 0.007
  expect_lt(max(abs(free$tau_data - true$tau_data)), 0.02)
})

test_that("ktauhat for copula data checks its input", {
  u <- runif(100)
  expect_error(ktauhat(c(u, 1.2), lagmax = 5), "copula data")
  expect_error(ktauhat(c(u, 0), lagmax = 5), "copula data")
  expect_error(ktauhat(c(u, NA), lagmax = 5), "copula data")
  expect_error(ktauhat(c(u, Inf), lagmax = 5), "copula data")
  expect_error(ktauhat(runif(30), lagmax = 20), "too few")
  expect_error(ktauhat(u, u, lagmax = 5), "'data' must be missing")
  expect_error(ktauhat(u, lagmax = 0), "lagmax")
  expect_warning(ktauhat(runif(100), lagmax = 5), "fewer than 150")
  expect_no_warning(ktauhat(runif(200), lagmax = 5))
})

test_that("armaorder with method kpacf finds the order of an AR(1) Clayton and of independent data", {
  skip_on_cran()
  m <- clayton_ar1()
  set.seed(7)
  ar1 <- vapply(1:50, function(i) {
    ao <- armaorder(tssim(m, 1000))
    ao$p[1] == 1L && ao$q[1] == 0L
  }, logical(1))
  expect_gte(mean(ar1), 0.9)
  ind <- vapply(1:50, function(i) {
    ao <- armaorder(runif(1000))
    ao$p[1] == 0L && ao$q[1] == 0L
  }, logical(1))
  expect_gte(mean(ind), 0.9)
})

test_that("armaorder returns the documented result and prints", {
  set.seed(8)
  u <- tssim(armacop(ar = 0.6), 500)
  ao <- armaorder(u, pmax = 2, qmax = 1)
  expect_s3_class(ao, c("armaorder", "data.frame"))
  expect_equal(nrow(ao), 6L)
  expect_equal(names(ao), c("p", "q", "P", "Q", "crit", "delta", "ar", "ma", "sar", "sma"))
  expect_false(is.unsorted(ao$crit))
  expect_equal(ao$delta, ao$crit - ao$crit[1])
  expect_equal(c(ao$p[1], ao$q[1]), c(1L, 0L))
  expect_equal(attr(ao, "method"), "kpacf")
  expect_equal(attr(ao, "n"), 500L)
  expect_equal(attr(ao, "K"), 20L)
  expect_equal(length(ao$ar[[1]]), 1L)
  expect_output(print(ao), "minimum distance")
  full <- armaorder(u, pmax = 3, qmax = 3)
  expect_output(print(full), "11 more orders")
  expect_output(print(full, n = 16), "^(?!.*more orders)", perl = TRUE)
  expect_output(print(full, n = 12), "4 more orders")
  # the coefficients at the optimum are those of a causal, invertible model close to the truth
  expect_lt(abs(ao$ar[[1]] - 0.6), 0.2)
  # the internal pacf equals stats::ARMAacf
  expect_equal(arma_pacf(c(0.5, 0.2), 0.3, 10), as.numeric(stats::ARMAacf(c(0.5, 0.2), 0.3, 10, pacf = TRUE)), tolerance = 1e-8)
})

test_that("armaorder: seasonal arguments and the grid warnings", {
  u <- runif(300)
  expect_error(armaorder(u, "kpacf", Pmax = 1), "seasonal orders need method = \"gaussian\"")
  expect_error(armaorder(u, "kpacf", Qmax = 1), "seasonal orders need")
  expect_error(armaorder(u, "kpacf", period = 12), "seasonal orders need")
  expect_error(armaorder(u, "gaussian", Pmax = 1), "'period' is required")
  expect_error(armaorder(c(u, 1.5)), "copula data")
  expect_warning(armaorder(u, pmax = 1, qmax = 1, K = 2), "'K' is less than")
  expect_warning(armaorder(u, "gaussian", pmax = 0, qmax = 0, Pmax = 5, Qmax = 5, period = 4), "orders are in the grid")
  expect_error(armaorder(u, pmax = -1), "non-negative")
})

test_that("armaorder is deterministic and leaves the random number state alone", {
  set.seed(9)
  u <- tssim(armacop(ar = c(0.5, 0.2)), 400)
  set.seed(10)
  s0 <- .Random.seed
  a <- armaorder(u, pmax = 2, qmax = 2)
  expect_identical(.Random.seed, s0)
  b <- armaorder(u, pmax = 2, qmax = 2)
  expect_identical(a, b)
  rm(.Random.seed, envir = globalenv())
  armaorder(u, pmax = 1, qmax = 1)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  set.seed(1)
})

test_that("armaorder with method gaussian ranks (2,0) first for a Gaussian AR(2) copula", {
  skip_on_cran()
  set.seed(11)
  u <- tssim(armacop(ar = c(0.5, 0.3)), 1000)
  ao <- armaorder(u, "gaussian", pmax = 2, qmax = 2)
  expect_equal(c(ao$p[1], ao$q[1], ao$P[1], ao$Q[1]), c(2L, 0L, 0L, 0L))
  expect_equal(attr(ao, "method"), "gaussian")
  expect_true(is.na(attr(ao, "K")))
  expect_equal(ao$crit[ao$p == 0 & ao$q == 0], 0)
  expect_equal(unname(ao$ar[[1]]), c(0.5, 0.3), tolerance = 0.12)
  # seasonal grid
  expect_no_error(armaorder(u, "gaussian", pmax = 1, qmax = 0, Pmax = 1, Qmax = 0, period = 4))
})

test_that("armaorder does not depend on the margin: monotone transformations of the data give the same result", {
  set.seed(12)
  u <- tssim(armacop(ar = 0.6), 400)
  x <- qgamma(u, 2)
  n <- length(x)
  base <- armaorder(rank(x) / (n + 1), pmax = 2, qmax = 2)
  for (g in list(exp, function(z) z^3, function(z) -1 / z)) {
    expect_identical(armaorder(rank(g(x)) / (n + 1), pmax = 2, qmax = 2), base)
  }
})

test_that("print.armaorder works on subsets of the result", {
  set.seed(13)
  a <- armaorder(tssim(armacop(ar = 0.6), 300), pmax = 2, qmax = 1)
  expect_output(print(a[1:3, ]), "minimum distance")
  expect_output(print(a[1:3, c("p", "q")]), "ARMA orders")
  expect_output(print(a[, c("p", "crit")]), "crit")
  expect_output(print(a[, c("ar", "ma")]), "ARMA orders")
  b <- a[1:2, ]
  attr(b, "method") <- NULL
  expect_output(print(b), "a criterion")
})
