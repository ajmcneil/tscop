test_that("a pure AR kpacf loses no information", {
  m <- sdvinecop(armacop(ar = c(0.5, 0.2)))
  li <- lostinfo(m)
  expect_equal(li[["nats"]], 0, tolerance = 1e-12)
  expect_equal(li[["fraction"]], 0, tolerance = 1e-12)
})

test_that("lostinfo matches a direct sum of the partial autocorrelations", {
  G <- armacop(ar = 0.7, ma = 0.4)
  m <- sdvinecop(G, tautol = 1e-2)
  alpha <- tscop:::gc_pacf(G, 400)
  x <- -0.5 * log1p(-alpha^2)
  K <- m@K
  li <- lostinfo(m)
  expect_equal(li[["nats"]], sum(x[-seq_len(K)]), tolerance = 1e-6)
  expect_equal(li[["fraction"]], sum(x[-seq_len(K)]) / sum(x), tolerance = 1e-6)
  expect_true(li[["fraction"]] > 0 && li[["fraction"]] < 1)
})

test_that("a smaller tautol loses less information", {
  G <- armacop(ar = 0.8, ma = 0.5)
  a <- lostinfo(sdvinecop(G, tautol = 1e-2))
  b <- lostinfo(sdvinecop(G, tautol = 1e-4))
  expect_lt(b[["nats"]], a[["nats"]])
  expect_lt(b[["fraction"]], a[["fraction"]])
})

test_that("maxlag truncation loses information, and unspecified models give NA", {
  G <- armacop(ar = 0.8, ma = 0.5)
  expect_gt(lostinfo(sdvinecop(G, maxlag = 2))[["fraction"]], lostinfo(sdvinecop(G))[["fraction"]])
  expect_true(all(is.na(lostinfo(sdvinecop(armacop(order = c(1, 1)))))))
  expect_error(lostinfo(1), "sdvinecop")
})

test_that("show prints the information lost, for models and fits", {
  m <- sdvinecop(armacop(ar = 0.7, ma = 0.4), tautol = 1e-2)
  expect_output(show(m), "information lost by truncation")
  set.seed(1)
  u <- tssim(m, 300)
  f <- tsfit(u, m, pseudo = FALSE)
  expect_output(show(f), "information lost by truncation")
  expect_equal(lostinfo(f), lostinfo(f@model))
})
