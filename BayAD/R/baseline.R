#' Fit the Bayesian RDT regression on reference data (FIDB)
#'
#' Fits the conjugate Bayesian linear regression used by BayAD,
#' \deqn{\ln(age) = \theta_0 + \theta_1 \ln(RDT + 1) + \varepsilon,\quad \varepsilon \sim N(0, \sigma^2).}
#' Following Parra et al. (2026, Forensic Sci Int 385:112964), the prior
#' \eqn{\theta \sim N(\mu_0, V_0)} is estimated by least squares on the reference
#' data after removing multivariate outliers, and is updated with a likelihood
#' sample from which influential observations (|DFFITS| > 2 sqrt(p/n)) have been
#' removed, giving the posterior \eqn{\theta | Y \sim N(\mu_1, V_1)} with
#' \eqn{V_1 = (V_0^{-1} + X'C^{-1}X)^{-1}} and
#' \eqn{\mu_1 = V_1 (V_0^{-1}\mu_0 + X'C^{-1}Y)}.
#'
#' @param age Numeric vector of documented ages (years).
#' @param rdt Numeric vector of root dentin translucency (mm).
#' @param outlier_quantile Quantile of the chi-square distribution used to flag
#'   Mahalanobis outliers for the prior sample (default 0.99).
#' @param remove_influential Logical; remove influential points (DFFITS) from the
#'   likelihood sample (default \code{TRUE}).
#' @return An object of class \code{bayad_model}: a list with \code{mu0},
#'   \code{V0}, \code{mu1}, \code{V1}, \code{sigma} (residual SD on the log scale),
#'   \code{r2}, \code{n_prior}, \code{n_lik}, and the reference data used.
#' @examples
#' set.seed(1)
#' rdt <- runif(300, 0, 12)
#' age <- exp(2.86 + 0.56 * log(rdt + 1) + rnorm(300, 0, 0.23))
#' m <- fit_bayad_model(age, rdt)
#' m$mu1
#' @export
fit_bayad_model <- function(age, rdt, outlier_quantile = 0.99, remove_influential = TRUE) {
  ok <- is.finite(age) & is.finite(rdt) & age > 0 & rdt >= 0
  y <- log(age[ok]); x <- log(rdt[ok] + 1)
  # prior sample: remove Mahalanobis outliers in (y, x)
  Z <- cbind(y, x)
  md <- stats::mahalanobis(Z, colMeans(Z), stats::cov(Z))
  keep0 <- md <= stats::qchisq(outlier_quantile, df = ncol(Z))
  X0 <- cbind(1, x[keep0]); y0 <- y[keep0]
  fit0 <- lm.fit(X0, y0)
  k <- ncol(X0) - 1
  s2_0 <- sum(fit0$residuals^2) / (length(y0) - k - 1)
  mu0 <- fit0$coefficients
  V0 <- s2_0 * solve(crossprod(X0))
  # likelihood sample: remove influential observations
  X1 <- X0; y1 <- y0
  if (remove_influential) {
    lmf <- stats::lm(y0 ~ x[keep0])
    dff <- stats::dffits(lmf)
    keep1 <- abs(dff) <= 2 * sqrt(ncol(X0) / length(y0))
    X1 <- X0[keep1, , drop = FALSE]; y1 <- y0[keep1]
  }
  fit1 <- lm.fit(X1, y1)
  s2 <- sum(fit1$residuals^2) / (length(y1) - k - 1)
  Cinv <- diag(1 / s2, length(y1))
  V0inv <- solve(V0)
  V1 <- solve(V0inv + crossprod(X1) / s2)
  mu1 <- as.vector(V1 %*% (V0inv %*% mu0 + crossprod(X1, y1) / s2))
  names(mu0) <- names(mu1) <- c("theta0", "theta1")
  r2 <- 1 - sum(fit1$residuals^2) / sum((y1 - mean(y1))^2)
  structure(list(mu0 = mu0, V0 = V0, mu1 = mu1, V1 = V1, sigma = sqrt(s2), r2 = r2,
                 n_prior = length(y0), n_lik = length(y1),
                 ref = data.frame(age = exp(y), rdt = rdt[ok])),
            class = "bayad_model")
}

#' Baseline BayAD posterior predictive distribution from RDT
#'
#' Computes the posterior predictive distribution of log age for an individual
#' with observed RDT: mean \eqn{x_0'\mu_1} and variance
#' \eqn{x_0'V_1x_0 + \sigma^2}, with \eqn{x_0 = (1, \ln(RDT+1))'}.
#'
#' @param rdt Observed root dentin translucency (mm).
#' @param model A \code{bayad_model} from \code{\link{fit_bayad_model}}, or
#'   \code{NULL} to use the published (rounded) coefficients supplied in
#'   \code{mu1}, \code{V1}, and \code{sigma}.
#' @param mu1,V1,sigma Posterior mean vector, posterior covariance matrix, and
#'   residual SD (log scale). Defaults are the rounded values reported for the
#'   univariate RDT model in Parra et al. (2026); because they are rounded,
#'   results can differ slightly from those obtained with the fitted model.
#' @param level Credible level for the interval (default 0.95).
#' @return A list with \code{mean_log}, \code{sd_log}, \code{estimate}
#'   (years, antilog of the predictive mean), and \code{interval} (years).
#' @examples
#' bayad_baseline(3.93)
#' @export
bayad_baseline <- function(rdt, model = NULL,
                           mu1 = c(2.86, 0.56),
                           V1 = 1e-5 * matrix(c(10.51, -5.67, -5.67, 3.34), 2),
                           sigma = 0.2299, level = 0.95) {
  if (!is.null(model)) { mu1 <- model$mu1; V1 <- model$V1; sigma <- model$sigma }
  x0 <- c(1, log(rdt + 1))
  m <- sum(x0 * mu1)
  s <- sqrt(as.numeric(t(x0) %*% V1 %*% x0) + sigma^2)
  z <- qnorm(1 - (1 - level) / 2)
  list(mean_log = m, sd_log = s, estimate = exp(m),
       interval = exp(c(lower = m - z * s, upper = m + z * s)), level = level)
}
