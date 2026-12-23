#' Hypothesis-specific (conditional) ages after updating
#'
#' Locates, on the log-age scale, the normal component of each hypothesis so
#' that the probability it assigns to its interval reflects the updated
#' probability \eqn{P(H_i|E)}, keeping the baseline SD. With
#' \code{method = "quantile"}: for the open upper interval,
#' \eqn{P(age \ge a | \mu_i, \sigma) = P(H_i|E)}; for the lowest interval,
#' \eqn{P(age < b | \mu_i, \sigma) = P(H_i|E)}; for an internal interval,
#' \eqn{\mu_i} gives interval mass \eqn{\min(P(H_i|E), p_{max})}, taking the
#' root closest to the baseline mean (the midpoint if \eqn{p_{max}} is reached).
#'
#' The upper-interval rule reproduces the published Brazilian case (46.02 years).
#' Conditional ages produced by other rules can be supplied directly to
#' \code{\link{integrate_gmm}} or \code{\link{bayad}} through \code{cond_ages}.
#'
#' @param mean_log,sd_log Baseline mean and SD of log age.
#' @param posterior Updated hypothesis probabilities.
#' @param breaks Hypothesis limits.
#' @param method Currently \code{"quantile"}.
#' @return Named vector of conditional ages (years).
#' @export
conditional_ages <- function(mean_log, sd_log, posterior, breaks = c(20, 35, 50, Inf),
                             method = "quantile") {
  K <- length(breaks) - 1; lb <- log(breaks); out <- numeric(K)
  for (i in seq_len(K)) {
    p <- min(max(posterior[i], 1e-6), 1 - 1e-6)
    if (i == K && is.infinite(breaks[K + 1])) {
      out[i] <- lb[K] - sd_log * qnorm(1 - p)
    } else if (i == 1) {
      out[i] <- lb[2] - sd_log * qnorm(p)
    } else {
      a <- lb[i]; b <- lb[i + 1]; mid <- (a + b) / 2
      mass <- function(m) pnorm(b, m, sd_log) - pnorm(a, m, sd_log)
      target <- min(p, mass(mid))
      if (target >= mass(mid) - 1e-12) { out[i] <- mid } else {
        side <- if (mean_log >= mid) 1 else -1
        out[i] <- uniroot(function(m) mass(m) - target,
                          sort(c(mid, mid + side * 10 * sd_log)))$root
      }
    }
  }
  stats::setNames(exp(out), interval_labels(breaks))
}

#' Integrate updated hypotheses in a Gaussian mixture (log-age scale)
#'
#' Weights are the normalized posterior probabilities,
#' \eqn{w_i = P(H_i|E) / \sum_k P(H_k|E)}. The point estimate is
#' \eqn{\exp(\sum_i w_i \ln(age_i))} and the mixture variance is
#' \eqn{V = \sum_i w_i(\sigma_i^2 + \mu_i^2) - \mu^2}.
#'
#' Credible intervals follow the BayAD convention: the mixture density is first
#' restricted to its central \code{support} region (suppressing the least
#' probable extremes; 0.68 corresponds to about one SD, 0.50 to the
#' interquartile range), and equal-tailed intervals at \code{levels} are
#' computed within that restricted density. Relative to the unrestricted
#' posterior, their coverage is \code{support * level}. Setting
#' \code{support = 1} gives ordinary equal-tailed intervals.
#'
#' @param posterior Updated hypothesis probabilities.
#' @param cond_ages Conditional ages (years) for each hypothesis.
#' @param sd_log Component SD(s) on the log scale (scalar or vector).
#' @param support Central support of the mixture (default 0.80).
#' @param levels Credible levels (default \code{c(0.80, 0.90, 0.95)}).
#' @return A list with \code{weights}, \code{estimate}, \code{mean_log},
#'   \code{variance_log}, \code{intervals} (matrix, years), and a
#'   \code{density} function of age.
#' @export
integrate_gmm <- function(posterior, cond_ages, sd_log, support = 0.80,
                          levels = c(0.80, 0.90, 0.95)) {
  w <- posterior / sum(posterior)
  mu <- log(cond_ages); s <- rep_len(sd_log, length(mu))
  m <- sum(w * mu)
  V <- sum(w * (s^2 + mu^2)) - m^2
  Fm <- function(x) sum(w * pnorm(x, mu, s))
  q <- function(u) uniroot(function(x) Fm(x) - u, c(min(mu) - 10 * max(s), max(mu) + 10 * max(s)), tol = 1e-10)$root
  base <- (1 - support) / 2
  iv <- t(sapply(levels, function(l) exp(c(q(base + support * (1 - l) / 2), q(base + support * (1 + l) / 2)))))
  dimnames(iv) <- list(paste0(levels * 100, "%"), c("lower", "upper"))
  dens <- function(age) sapply(age, function(a) sum(w * dnorm(log(a), mu, s)) / a)
  list(weights = w, estimate = exp(m), mean_log = m, variance_log = V,
       support = support, intervals = iv, density = dens)
}

#' Complete BayAD analysis for one individual
#'
#' Runs Steps 1-6 of the BayAD procedure: baseline posterior from RDT,
#' partition into hypotheses (conditional on the minimum age), hypothesis-specific
#' updating with complementary evidence, Gaussian-mixture integration, and the
#' combined likelihood ratio \eqn{LR(final) = LR(initial) \times \sum_i w_i LR_i}.
#'
#' @param rdt Observed RDT (mm). Ignored if \code{baseline} is supplied.
#' @param evidence Matrix or named list of \eqn{P(E_j|H_i)} (see
#'   \code{\link{evidence_interval}}, \code{\link{evidence_neighbors}}).
#' @param include Sources multiplied into the LR (see \code{\link{update_hypotheses}}).
#' @param lr_initial LR of the baseline estimate, LR(model) x LR(estimated age).
#' @param baseline Optional list with \code{mean_log} and \code{sd_log}
#'   (e.g., from \code{\link{bayad_baseline}}).
#' @param prior Optional prior hypothesis probabilities (overrides the partition).
#' @param cond_ages Optional conditional ages (overrides \code{\link{conditional_ages}}).
#' @param breaks Hypothesis limits.
#' @param support,levels Passed to \code{\link{integrate_gmm}}.
#' @param ... Passed to \code{\link{bayad_baseline}}.
#' @return An object of class \code{bayad}.
#' @export
bayad <- function(rdt = NULL, evidence, include = NULL, lr_initial = NA,
                  baseline = NULL, prior = NULL, cond_ages = NULL,
                  breaks = c(20, 35, 50, Inf), support = 0.80,
                  levels = c(0.80, 0.90, 0.95), ...) {
  if (is.null(baseline)) baseline <- bayad_baseline(rdt, ...)
  if (is.null(prior)) prior <- hypothesis_probs(baseline$mean_log, baseline$sd_log, breaks)
  up <- update_hypotheses(prior, evidence, include)
  if (is.null(cond_ages)) cond_ages <- conditional_ages(baseline$mean_log, baseline$sd_log, up$posterior, breaks)
  g <- integrate_gmm(up$posterior, cond_ages, baseline$sd_log, support, levels)
  lr_avg <- sum(g$weights * up$lr)
  structure(list(baseline = baseline, prior = prior, update = up, cond_ages = cond_ages,
                 gmm = g, lr_evidence = lr_avg, lr_initial = lr_initial,
                 lr_final = lr_initial * lr_avg, breaks = breaks), class = "bayad")
}

#' @export
print.bayad <- function(x, digits = 3, ...) {
  cat("BayAD age-at-death analysis\n")
  cat(sprintf("  Baseline estimate: %.2f years\n", x$baseline$estimate %||% exp(x$baseline$mean_log)))
  tab <- data.frame(prior = x$prior, LR = x$update$lr, posterior = x$update$posterior,
                    weight = x$gmm$weights, cond_age = x$cond_ages)
  print(round(tab, digits))
  cat(sprintf("  Integrated estimate: %.2f years\n", x$gmm$estimate))
  cat(sprintf("  Credible intervals (within central %g%% support):\n", 100 * x$gmm$support))
  print(round(x$gmm$intervals, 2))
  cat(sprintf("  LR(E)avg = %.1f; LR(initial) = %s; LR(final) = %s\n", x$lr_evidence,
              format(x$lr_initial, big.mark = ","), format(signif(x$lr_final, 4), big.mark = ",")))
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
