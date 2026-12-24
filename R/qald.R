#' @noRd
qald <- function(p, mu = 0, sigma = 1, tau = 0.5,
                 lower.tail = TRUE, log.p = FALSE) {
  if (any(sigma <= 0)) stop("sigma must be > 0")
  if (any(tau <= 0 | tau >= 1)) stop("tau must be in (0, 1)")
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  ifelse(p < tau,
         mu + sigma / (1 - tau) * log(p / tau),
         mu - sigma / tau * log((1 - p) / (1 - tau)))
}