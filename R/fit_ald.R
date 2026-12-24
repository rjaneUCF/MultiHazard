#' @noRd
fit_ald <- function(y) {

# ALD log-likelihood (tau parametrization)
ald_loglik <- function(y, mu, sigma, tau) {
  u <- (y - mu) / sigma
  length(y) * log(tau * (1 - tau)) - length(y) * log(sigma) -
    sum(u * (tau - (u < 0)))
}

# Negative log-likelihood on unconstrained scale
nll <- function(par) {
  mu <- par[1]; sigma <- exp(par[2]); tau <- plogis(par[3])
  -ald_loglik(y, mu, sigma, tau)
}

start <- c(median(y), log(mean(abs(y - median(y)))), 0)
opt <- optim(start, nll, method = "Nelder-Mead",
             control = list(maxit = 2000))
if (opt$convergence != 0) warning("optim did not converge")

est <- c(mu = opt$par[1], sigma = exp(opt$par[2]), tau = plogis(opt$par[3]))

list(estimate = est,
     logLik = -opt$value,
     AIC = 2 * opt$value + 2 * 3,
     convergence = opt$convergence)
}