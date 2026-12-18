# Model-free Kendall partial autocorrelations of copula data (the "numeric" method of ktauhat), the
# class "ktauhat" shared by all results, and its plot method.

# h-functions are clamped away from 0 and 1
kpacf_np_clamp <- function(x) pmin(pmax(x, 1e-10), 1 - 1e-10)

# Sequential nonparametric estimate: at lag k the tau of the current pairs, then a "tll" pair copula (local
# likelihood on the probit scale) is fitted to them and its h-functions give the pairs of lag k + 1. No family is
# assumed. The method wraps this in a fixed seed: the fitting code creates a random number state, and the result
# must not change the caller's.
kpacf_np <- function(u, lagmax) {
  n <- length(u)
  A <- u[-n]
  B <- u[-1L]
  tau <- numeric(lagmax)
  for (k in seq_len(lagmax)) {
    tau[k] <- kendall_tau(A, B)
    if (k < lagmax) {
      cop <- rvinecopulib::bicop(cbind(A, B), family_set = "tll", nonpar_method = "quadratic")
      m <- length(A)
      Anew <- kpacf_np_clamp(rvinecopulib::hbicop(cbind(A[-m], B[-m]), cond_var = 2L, family = cop))
      Bnew <- kpacf_np_clamp(rvinecopulib::hbicop(cbind(A[-1L], B[-1L]), cond_var = 1L, family = cop))
      A <- Anew
      B <- Bnew
    }
  }
  tau
}

#' @describeIn ktauhat Copula data without a model (`object` a numeric vector): the Kendall partial autocorrelations
#'   estimated sequentially without assuming any pair copula. At each lag the estimate is Kendall's tau of the current
#'   pairs; a pair copula is then fitted to them by local likelihood (`rvinecopulib::bicop` with `family_set = "tll"`)
#'   and its h-functions give the pairs of the next lag. The estimate is the kpacf if the process has a stationary
#'   d-vine representation, in particular for every process with infinite-order pair copula dependence of the
#'   Gaussian-ARMA kind. `data` must not be given. An error for values outside (0, 1), missing values or fewer than
#'   `lagmax + 12` observations, and a warning for fewer than 150. The result has the columns `lag`, `tau_data` and `n`
#'   only; the fitted pair copulas are not kept. [armaorder()] uses this estimate.
#' @export
setMethod("ktauhat", "numeric", function(object, data, lagmax = 20, ...) {
  if (!missing(data)) stop("'data' must be missing: for copula data alone the call is ktauhat(u)", call. = FALSE)
  u <- as.numeric(object)
  if (anyNA(u) || any(!is.finite(u)) || any(u <= 0 | u >= 1)) {
    stop("'object' must be copula data in (0, 1) without missing values", call. = FALSE)
  }
  if (!is.numeric(lagmax) || length(lagmax) != 1L || is.na(lagmax) || lagmax < 1 || lagmax != round(lagmax)) {
    stop("'lagmax' must be a positive whole number", call. = FALSE)
  }
  n <- length(u)
  if (n < lagmax + 12) stop("too few observations: at least 'lagmax' + 12 are needed", call. = FALSE)
  if (n < 150) warning("fewer than 150 observations: the model-free estimate has only been tested for n >= 200", call. = FALSE)
  out <- data.frame(lag = seq_len(lagmax), tau_data = with_fixed_seed(1L, kpacf_np(u, as.integer(lagmax))), n = n - seq_len(lagmax))
  class(out) <- c("ktauhat", "data.frame")
  out
})

# Autocorrelations at lags 1, ..., L from partial autocorrelations at lags 1, ..., L (inverse Durbin-Levinson)
pacf_to_acf <- function(alpha) {
  rho <- numeric(length(alpha))
  phi <- numeric(0)
  v <- 1
  for (k in seq_along(alpha)) {
    rho[k] <- sum(phi * rev(rho[seq_len(k - 1L)])) + alpha[k] * v
    phi <- c(phi - alpha[k] * rev(phi), alpha[k])
    v <- v * (1 - alpha[k]^2)
  }
  rho
}

# kacf: Kendall's tau of the autocorrelations of the Gaussian process whose pacf is sin(pi tau / 2)
kpacf_to_kacf <- function(tau) (2 / pi) * asin(pmin(pmax(pacf_to_acf(sin(pi * tau / 2)), -1), 1))

#' Plot Kendall partial autocorrelations
#'
#' Plot method for the result of [ktauhat()]. Two panels by default.
#'
#' `which = "kpacf"` draws spikes at the estimated Kendall partial autocorrelations `tau_data`. If the result has
#' `tau_model` (the model-based methods) it is drawn as points, and if it has `lo` and `hi` (`B > 0`) these are drawn as a
#' band. For the model-free estimate, which has no `tau_model`, the panel shows approximate pointwise 95% limits
#' \eqn{\pm 1.96 \times 2 / (3\sqrt{n})}, the limits of Kendall's tau for independent pairs; the dependence of the series
#' makes them approximate, and they are not a test of the ARMA order.
#'
#' `which = "kacf"` draws the autocorrelations of the Gaussian twin on Kendall's scale. The twin of a kpacf
#' \eqn{\tau_k} is the Gaussian process whose partial autocorrelations are \eqn{\sin(\pi\tau_k/2)}; its autocorrelations
#' at lags \eqn{1, \dots, L} follow from the partial autocorrelations at those lags by the inverse Durbin-Levinson
#' recursion, and are converted back with \eqn{\tau = (2/\pi)\arcsin\rho}. They are drawn for the data and, if present,
#' the model. There are no limits. This shows how much serial dependence there is on a scale familiar from the
#' ordinary ACF, and after fitting whether the model reproduces it.
#'
#' @param x the result of [ktauhat()].
#' @param which `"kpacf"`, `"kacf"` or both (default): a single value draws one panel, for use in a layout of
#'   your own; both draw two panels side by side.
#' @param ... graphical parameters passed to the panels.
#' @return Invisibly a data frame with the columns `lag`, `kpacf` and `kacf` (the data) and, if `x` has `tau_model`,
#'   `kpacf_model` and `kacf_model`.
#' @seealso [ktauhat()], [armaorder()]
#' @method plot ktauhat
#' @export
#' @examples
#' set.seed(1)
#' u <- tssim(armacop(ar = 0.6), 500)
#' plot(ktauhat(u, lagmax = 12))
plot.ktauhat <- function(x, which = c("kpacf", "kacf"), ...) {
  which <- match.arg(which, several.ok = TRUE)
  lag <- x$lag
  tm <- if ("tau_model" %in% names(x)) x$tau_model else NULL
  res <- data.frame(lag = lag, kpacf = x$tau_data, kacf = kpacf_to_kacf(x$tau_data))
  if (!is.null(tm)) {
    res$kpacf_model <- tm
    res$kacf_model <- kpacf_to_kacf(tm)
  }
  if (length(which) > 1L) {
    old <- graphics::par(mfrow = c(1L, 2L))
    on.exit(graphics::par(old))
  }
  panel <- function(y, ym, defaults, band = NULL) {
    args <- utils::modifyList(c(list(type = "h", lwd = 3, xlab = "lag"), defaults), list(...))
    args$ylim <- if (is.null(args$ylim)) range(0, y, ym, band) else args$ylim
    do.call(graphics::plot, c(list(lag, y), args))
    graphics::abline(h = 0, col = "grey")
  }
  if ("kpacf" %in% which) {
    has_band <- all(c("lo", "hi") %in% names(x))
    lim <- if (is.null(tm)) stats::qnorm(0.975) * 2 / (3 * sqrt(x$n)) else NULL
    panel(x$tau_data, c(tm, if (has_band) c(x$lo, x$hi)), list(ylab = "Kendall partial autocorrelation",
          main = "kpacf"), if (!is.null(lim)) c(lim, -lim))
    if (has_band) {
      graphics::lines(lag, x$lo, type = "s", lty = 2, col = 4)
      graphics::lines(lag, x$hi, type = "s", lty = 2, col = 4)
    }
    if (!is.null(lim)) {
      graphics::lines(lag, lim, type = "s", lty = 2, col = 4)
      graphics::lines(lag, -lim, type = "s", lty = 2, col = 4)
    }
    if (!is.null(tm)) graphics::points(lag, tm, pch = 19, col = 2)
  }
  if ("kacf" %in% which) {
    panel(res$kacf, res$kacf_model, list(ylab = "Kendall autocorrelation of the Gaussian twin", main = "kacf"))
    if (!is.null(tm)) graphics::points(lag, res$kacf_model, pch = 19, col = 2)
  }
  invisible(res)
}
