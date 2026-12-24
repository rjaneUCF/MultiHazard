#' @noRd
dald <- function(x, mu = 0, sigma = 1, tau = 0.5, log = FALSE) {
  if (any(sigma <= 0)) stop("sigma must be > 0")
  if (any(tau <= 0 | tau >= 1)) stop("tau must be in (0, 1)")
  u <- (x - mu) / sigma
  ld <- log(tau * (1 - tau)) - log(sigma) - u * (tau - (u < 0))
  if (log) ld else exp(ld)
}