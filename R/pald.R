#' @noRd
pald <- function(q, mu = 0, sigma = 1, tau = 0.5,
                 lower.tail = TRUE, log.p = FALSE) {
  if (any(sigma <= 0)) stop("sigma must be > 0")
  if (any(tau <= 0 | tau >= 1)) stop("tau must be in (0, 1)")
  u <- (q - mu) / sigma
  p <- ifelse(u < 0,
              tau * exp((1 - tau) * u),
              1 - (1 - tau) * exp(-tau * u))
  if (!lower.tail) p <- 1 - p
  if (log.p) log(p) else p
}
