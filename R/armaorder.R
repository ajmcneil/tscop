# Provisional ARMA orders for copula data: ranking by minimum distance to the model-free kpacf ("kpacf") or by the
# BIC of Gaussian (seasonal) ARMA copulas ("gaussian").

# Evaluate an expression with a fixed seed, restoring the caller's random number state
with_fixed_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Minimum squared distance between alpha = sin(pi tau / 2) and the pacf of an ARMA(p, q), over the coefficients
# (mapped from an unconstrained vector, so that only causal and invertible models are searched); the start at zero
# and `nstart` random starts, with a fixed internal seed
armaorder_kpacf <- function(tau, n, pmax, qmax, nstart = 4L) {
  K <- length(tau)
  alpha <- sin(pi * tau / 2)
  starts <- with_fixed_seed(1L, matrix(stats::runif(nstart * (pmax + qmax), -1, 1), nstart))
  one <- function(p, q) {
    coefs <- function(z) list(ar = free_to_ar(z[seq_len(p)]), ma = free_to_ma(z[p + seq_len(q)]))
    dist <- function(z) {
      cf <- coefs(z)
      d <- sum((alpha - arma_pacf(cf$ar, cf$ma, K))^2)
      if (is.finite(d)) d else 1e6
    }
    if (p + q == 0L) return(list(D = sum(alpha^2), ar = numeric(0), ma = numeric(0)))
    init <- rbind(0, starts[, seq_len(p + q), drop = FALSE])
    fits <- lapply(seq_len(nrow(init)), function(i) stats::nlminb(init[i, ], dist, lower = -4, upper = 4))
    best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "objective"))]]
    c(list(D = best$objective), coefs(best$par))
  }
  orders <- expand.grid(p = 0:pmax, q = 0:qmax, P = 0L, Q = 0L)
  res <- Map(one, orders$p, orders$q)
  orders$crit <- n * vapply(res, `[[`, numeric(1), "D") + (orders$p + orders$q) * log(n)
  for (v in c("ar", "ma")) orders[[v]] <- lapply(res, `[[`, v)
  orders$sar <- orders$sma <- rep(list(numeric(0)), nrow(orders))
  orders
}

# BIC of Gaussian (seasonal) ARMA copulas fitted by maximum likelihood; the independence model has criterion 0
armaorder_gaussian <- function(u, pmax, qmax, Pmax, Qmax, period) {
  n <- length(u)
  orders <- expand.grid(p = 0:pmax, q = 0:qmax, P = 0:Pmax, Q = 0:Qmax)
  one <- function(p, q, P, Q) {
    none <- list(crit = Inf, ar = numeric(0), ma = numeric(0), sar = numeric(0), sma = numeric(0))
    if (p + q + P + Q == 0L) {
      none$crit <- 0
      return(none)
    }
    fit <- tryCatch(suppressWarnings(tsfit(u, armacop(order = c(p, q), seasonal = c(P, Q),
                                                       period = if (P + Q > 0L) period else NA))),
                    error = function(e) NULL)
    if (is.null(fit)) return(none)
    ll <- as.numeric(logLik(fit))
    if (!is.finite(ll)) return(none)
    m <- fit@model@pars
    list(crit = -2 * ll + (p + q + P + Q) * log(n), ar = m$ar, ma = m$ma, sar = m$sar, sma = m$sma)
  }
  res <- Map(one, orders$p, orders$q, orders$P, orders$Q)
  orders$crit <- vapply(res, `[[`, numeric(1), "crit")
  for (v in c("ar", "ma", "sar", "sma")) orders[[v]] <- lapply(res, `[[`, v)
  nf <- sum(!is.finite(orders$crit))
  if (nf > 0L) warning(nf, if (nf == 1L) " order" else " orders", " could not be fitted and got criterion Inf", call. = FALSE)
  orders
}

#' Provisional ARMA orders for copula data
#'
#' Ranks the orders of an ARMA copula by one of two methods that can be compared. The result is a starting point:
#' the order is then fitted in the usual way, for example
#'
#' ```
#' ao <- armaorder(u)
#' fit <- tsfit(u, armacop(order = c(ao$p[1], ao$q[1])))
#' auto <- autodvinecop(u, fit, nreplace = 10)
#' ```
#'
#' `u` must be copula data: pseudo-observations (ranks divided by `n + 1`) or probability integral transforms from a
#' fitted margin. Raw data have to be converted first. Applied to the ranks, both methods are invariant to monotone
#' transformations of the data, and do not depend on the margin, whatever its shape.
#'
#' **`method = "kpacf"`** (non-seasonal orders only). The Kendall partial autocorrelations are estimated
#' without assuming any pair copula by [ktauhat()] (`lagmax = K`) and the ARMA(p, q) orders are ranked by
#' \deqn{n \min_\eta \sum_{k \le K} \{\hat\alpha_k - \alpha_k(\eta)\}^2 + (p + q)\log n,}
#' where \eqn{\hat\alpha_k = \sin(\pi\hat\tau_k/2)} and \eqn{\alpha_k(\eta)} is the partial autocorrelation function of
#' the ARMA(p, q) process with coefficients \eqn{\eta}. The scale \eqn{\alpha} is used (not \eqn{\tau}): near independence
#' \eqn{\mathrm{var}\,\hat\alpha_k \approx \pi^2/(9n)}, close to the constant weight that is consistent with the
#' \eqn{\log n} penalty. The minimisation is over coefficients mapped from an unconstrained vector, so only causal
#' and invertible models are searched, with the start at zero and four further random starts. The starts use a
#' fixed internal seed and leave the random number state of the caller unchanged: the result is deterministic.
#' The independence model (0, 0) has distance \eqn{\sum_k \hat\alpha_k^2}. This method does not depend on the Gaussian
#' scale: it can find the right order when the copulas at the early lags are not Gaussian, where Gaussian
#' likelihood methods overfit.
#'
#' **`method = "gaussian"`**. \eqn{-2\log L + (p + q + P + Q)\log n} for the Gaussian [armacop()] of that order, fitted by
#' [tsfit()] to `u` (the likelihood of the normal scores with variance fixed at 1). Seasonal orders are allowed:
#' `period` (for example 12 or 4) is required if `Pmax + Qmax > 0`. The independence model has criterion 0. An order
#' whose fit fails gets `Inf`, with a warning giving the number of failures.
#'
#' The criteria are comparable within a method, not between methods. If the grid has more than 32 orders
#' (`(pmax + 1)(qmax + 1)(Pmax + 1)(Qmax + 1)`) a warning gives the number of fits for `"gaussian"`, each a maximum
#' likelihood fit, and suggests smaller maxima.
#'
#' @param u copula data in (0, 1) without missing values (see Details).
#' @param method `"kpacf"` (default) or `"gaussian"`.
#' @param pmax,qmax the largest non-seasonal AR and MA orders (default 3).
#' @param Pmax,Qmax the largest seasonal AR and MA orders (default 0; `method = "gaussian"` only).
#' @param period the seasonal period, required for `method = "gaussian"` if `Pmax + Qmax > 0`.
#' @param K the number of Kendall partial autocorrelations used by `"kpacf"` (default 20; ignored by `"gaussian"`).
#'   A warning is given if `K < 2 * pmax + qmax`, the smallest value for which the orders in the grid can be told
#'   apart in the population.
#' @return A data frame of class `c("armaorder", "data.frame")`, one row per order, best first (ties by the total
#'   order), with the columns `p`, `q`, `P`, `Q`, `crit`, `delta` (the criterion minus the best) and the list columns
#'   `ar`, `ma`, `sar` and `sma` of the coefficients at the optimum (the minimum-distance fit for `"kpacf"`, the maximum
#'   likelihood for `"gaussian"`), which can be used as starting values. The attributes are `method`, `n` and `K`
#'   (`NA` for `"gaussian"`). The `print` method shows the first `n` (default 5) rows without the list columns.
#' @seealso [ktauhat()], [armacop()], [tsfit()], [autodvinecop()]
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' u <- tssim(armacop(ar = 0.6), 500)
#' armaorder(u)
#' armaorder(u, "gaussian", pmax = 2, qmax = 2)
#' }
armaorder <- function(u, method = c("kpacf", "gaussian"), pmax = 3, qmax = 3,
                      Pmax = 0, Qmax = 0, period = NULL, K = 20) {
  method <- match.arg(method)
  whole <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x != round(x)) {
      stop("'", nm, "' must be a non-negative whole number", call. = FALSE)
    }
  }
  for (nm in c("pmax", "qmax", "Pmax", "Qmax")) whole(get(nm), nm)
  if (!is.numeric(K) || length(K) != 1L || is.na(K) || K < 1 || K != round(K)) stop("'K' must be a positive whole number", call. = FALSE)
  u <- as.numeric(u)
  if (anyNA(u) || any(!is.finite(u)) || any(u <= 0 | u >= 1)) {
    stop("'u' must be copula data in (0, 1) without missing values", call. = FALSE)
  }
  n <- length(u)
  if (method == "kpacf") {
    if (Pmax > 0 || Qmax > 0 || !is.null(period)) stop("seasonal orders need method = \"gaussian\"", call. = FALSE)
  } else if (Pmax + Qmax > 0 && is.null(period)) {
    stop("'period' is required for seasonal orders", call. = FALSE)
  } else if (n < 12) {
    stop("too few observations", call. = FALSE)
  }
  ngrid <- (pmax + 1) * (qmax + 1) * (Pmax + 1) * (Qmax + 1)
  if (ngrid > 32) {
    warning(ngrid, " orders are in the grid", if (method == "gaussian") paste0(": ", ngrid - 1, " maximum likelihood fits"),
            "; consider smaller 'pmax', 'qmax'", if (Pmax + Qmax > 0) ", 'Pmax', 'Qmax'", call. = FALSE)
  }
  if (method == "kpacf") {
    if (K < 2 * pmax + qmax) {
      warning("'K' is less than 2 * pmax + qmax: the orders in the grid cannot be told apart in the population", call. = FALSE)
    }
    tau <- ktauhat(u, lagmax = K)$tau_data
    res <- armaorder_kpacf(tau, n, pmax, qmax)
  } else {
    res <- armaorder_gaussian(u, pmax, qmax, Pmax, Qmax, period)
  }
  res <- res[order(res$crit, res$p + res$q + res$P + res$Q), , drop = FALSE]
  res$delta <- res$crit - res$crit[1L]
  res <- res[, c("p", "q", "P", "Q", "crit", "delta", "ar", "ma", "sar", "sma")]
  rownames(res) <- NULL
  class(res) <- c("armaorder", "data.frame")
  attr(res, "method") <- method
  attr(res, "n") <- n
  attr(res, "K") <- if (method == "kpacf") as.integer(K) else NA_integer_
  res
}

#' @param x for `print`: the result of `armaorder`.
#' @param n for `print`: the number of rows shown (default 5).
#' @param ... for `print`: passed to the print method of the data frame.
#' @rdname armaorder
#' @method print armaorder
#' @export
print.armaorder <- function(x, n = 5L, ...) {
  method <- attr(x, "method")
  what <- if (identical(method, "kpacf")) paste0("minimum distance to the model-free kpacf (K = ", attr(x, "K"), ")")
          else if (identical(method, "gaussian")) "BIC of Gaussian ARMA copulas"
          else "a criterion"
  nobs <- attr(x, "n")
  cat("ARMA orders ranked by ", what, if (!is.null(nobs)) paste0(", n = ", nobs), "\n", sep = "")
  # a subset of the result keeps the class: print the plain columns that are there
  show <- as.data.frame(unclass(x)[intersect(c("p", "q", "P", "Q", "crit", "delta"), names(x))])
  if (all(c("P", "Q") %in% names(show)) && all(show$P == 0L & show$Q == 0L)) show <- show[, setdiff(names(show), c("P", "Q")), drop = FALSE]
  print(utils::head(show, n), digits = 4, ...)
  if (nrow(show) > n) cat("... ", nrow(show) - n, " more orders\n", sep = "")
  invisible(x)
}
