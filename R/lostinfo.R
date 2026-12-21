# Information lost by truncating a d-vine process at its effective lag.

# For a kpacf with partial autocorrelations alpha_k of the Gaussian twin (alpha_k = sin(pi tau_k / 2)),
# the information in lag k is x_k = -1/2 log(1 - alpha_k^2) nats per observation. The total information of the
# process is I = sum_{k >= 1} x_k = 1/2 log(gamma_0 / sigma^2) (the log of the ratio of the variance of the
# twin to its innovation variance), and truncating at lag K loses delta_K = sum_{k > K} x_k. The sum beyond the
# computed lags L is extrapolated: geometrically if the last two partial autocorrelations decay quickly, and
# with the 1/k^2 bound otherwise. Returns c(nats = delta_K, fraction = delta_K / I), NA if the kpacf is
# missing or unspecified; the fraction is 0 for a process with no dependence (I = 0).
dv_lost_info <- function(kpacf, K) {
  na <- c(nats = NA_real_, fraction = NA_real_)
  if (is.null(kpacf) || is.na(K) || !gc_is_specified(kpacf)) return(na)
  L <- max(min(5000L, max(100L, 4L * as.integer(K))), as.integer(K) + 2L)
  alpha <- gc_pacf(kpacf, L)
  x <- -0.5 * log1p(-alpha^2)
  aL <- abs(alpha[L])
  extra <- 0
  if (aL > 1e-12) {
    r <- aL / abs(alpha[L - 1L])
    extra <- if (is.finite(r) && r < 0.95) x[L] * r^2 / (1 - r^2) else x[L] * L
  }
  total <- sum(x) + extra
  lost <- sum(x[(K + 1L):L]) + extra
  c(nats = lost, fraction = if (total > 0) lost / total else 0)
}

#' Information lost by truncating a d-vine process
#'
#' The fitted and simulated process of an [sdvinecop-class] model is a Markov chain of finite order, the
#' effective lag `K` (see [sdvinecop()]). `lostinfo()` quantifies what this truncation of the kpacf costs.
#'
#' With \eqn{\alpha_k = \sin(\pi\tau_k/2)} the partial autocorrelations of the Gaussian twin of the kpacf, the
#' information in lag \eqn{k} is \eqn{-\tfrac12\log(1-\alpha_k^2)} nats per observation. Truncating at lag
#' \eqn{K} loses
#' \deqn{\delta_K = -\tfrac12 \sum_{k>K} \log(1-\alpha_k^2),}
#' out of the total \eqn{-\tfrac12 \sum_{k\ge 1} \log(1-\alpha_k^2) = \tfrac12\log(\gamma_0/\sigma^2)}, which
#' is the information in the process about the present given the whole past. For a sample of size \eqn{n} the
#' expected loss of log-likelihood is \eqn{n\delta_K}, on the scale of differences of AIC and BIC. A pure AR
#' kpacf loses nothing. For a tail family other than `"gauss"` the Gaussian twin is used, so the values are
#' approximate. The sum beyond the lags computed is extrapolated.
#'
#' @param object an [sdvinecop-class] or [sdvinecopfit-class] object.
#' @return a named numeric vector: `nats`, the information lost per observation, and `fraction`, the share of
#'   the total information of the process that this is (0 for a process without dependence); `NA` if the
#'   kpacf coefficients are unspecified.
#' @seealso [sdvinecop()], [tsfit()]
#' @export
#' @examples
#' m <- sdvinecop(armacop(ar = 0.7, ma = 0.3), tautol = 1e-2)
#' m@K
#' lostinfo(m)
lostinfo <- function(object) {
  if (is(object, "sdvinecopfit")) object <- object@model
  if (!is(object, "sdvinecop")) stop("'object' must be an sdvinecop or sdvinecopfit object")
  dv_lost_info(object@kpacf, object@K)
}

# The line of 'show' giving the information lost by truncation.
dv_show_lostinfo <- function(object) {
  li <- dv_lost_info(object@kpacf, object@K)
  if (anyNA(li)) return(invisible())
  cat("information lost by truncation: ", format(li[["nats"]], digits = 2), " nats per observation (",
      format(100 * li[["fraction"]], digits = 2), "% of the total)\n", sep = "")
}
