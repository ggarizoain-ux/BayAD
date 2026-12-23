#' Probabilities of age hypotheses from a log-normal age distribution
#'
#' Partitions a normal distribution of log age into mutually exclusive intervals
#' \code{[breaks[i], breaks[i+1])}, \strong{conditional on age >= \code{lower}}:
#' \deqn{P(H_i) = \frac{F(b_i) - F(a_i)}{1 - F(lower)}.}
#' Conditioning on the minimum adult age corrects the error noted in review of
#' the earlier script, in which the first interval was computed from minus
#' infinity rather than from \code{lower}.
#'
#' @param mean_log,sd_log Mean and SD of log age.
#' @param breaks Interval limits in years; the first element is the minimum age
#'   (default \code{c(20, 35, 50, Inf)}, operational intervals inspired by
#'   Buikstra and Ubelaker, 1994).
#' @return Named numeric vector of hypothesis probabilities summing to 1.
#' @examples
#' hypothesis_probs(log(43.07), 0.2299)
#' @export
hypothesis_probs <- function(mean_log, sd_log, breaks = c(20, 35, 50, Inf)) {
  stopifnot(length(breaks) >= 3, all(diff(breaks) > 0))
  cdf <- pnorm(log(breaks), mean_log, sd_log)
  p <- diff(cdf) / (1 - cdf[1])
  stats::setNames(p, interval_labels(breaks))
}

interval_labels <- function(breaks) {
  n <- length(breaks)
  lab <- paste0("[", breaks[-n], ",", breaks[-1], ")")
  lab[n - 1] <- paste0("[", breaks[n - 1], ",Inf)")
  lab
}

#' Express a method's age interval as evidence for each hypothesis
#'
#' Represents a published age interval (or a mean and SD) as a normal age
#' distribution \eqn{N(\mu, \sigma)} and returns its probability mass within each
#' hypothesis interval, \eqn{P(E|H_i)}. By default the interval is treated as a
#' central \code{coverage} range: \eqn{\mu} = midpoint and
#' \eqn{\sigma = (upper - lower) / (2 z_{(1+coverage)/2})} (3.92 for 95\%).
#'
#' This is a pragmatic approximation: phase-based methods report empirical
#' ranges whose within-phase distribution is unknown. When phase-specific means
#' and SDs are published, pass them through \code{mean} and \code{sd}.
#'
#' @param lower,upper Interval limits (years). Ignored if \code{mean} and
#'   \code{sd} are given.
#' @param coverage Nominal coverage of the interval (default 0.95).
#' @param mean,sd Optional mean and SD (years) of the age distribution.
#' @param breaks Hypothesis limits (see \code{\link{hypothesis_probs}}).
#' @return Named vector of \eqn{P(E|H_i)} (not renormalized), with attributes
#'   \code{mean} and \code{sd}.
#' @examples
#' evidence_interval(21, 46)   # pubic symphysis, Brazilian case
#' @export
evidence_interval <- function(lower = NULL, upper = NULL, coverage = 0.95,
                              mean = NULL, sd = NULL, breaks = c(20, 35, 50, Inf)) {
  if (is.null(mean) || is.null(sd)) {
    z <- qnorm((1 + coverage) / 2)
    mean <- (lower + upper) / 2
    sd <- (upper - lower) / (2 * z)
  }
  p <- diff(pnorm(breaks, mean, sd))
  structure(stats::setNames(p, interval_labels(breaks)), mean = mean, sd = sd)
}

#' Evidence from an empirical age distribution (e.g., FIDB nearest neighbors)
#'
#' @param ages Documented ages of the reference individuals.
#' @param breaks Hypothesis limits.
#' @return Named vector with the proportion of \code{ages} in each interval.
#' @examples
#' evidence_neighbors(c(30, 36, 38, 40, 41, 44, 47, 51, 52, 53))
#' @export
evidence_neighbors <- function(ages, breaks = c(20, 35, 50, Inf)) {
  ages <- ages[ages >= breaks[1]]
  p <- as.numeric(table(cut(ages, breaks, right = FALSE))) / length(ages)
  stats::setNames(p, interval_labels(breaks))
}

#' Ages of the k reference individuals with RDT closest to the case
#'
#' Parra et al. (2026) evaluated neighborhoods of 3 to 100 individuals; the
#' correlation between neighbors' mean age and documented age peaked
#' (r = 0.80) at k = 10, hence the default.
#'
#' @param rdt Observed RDT of the case (mm).
#' @param ref Data frame with columns \code{rdt} and \code{age}.
#' @param k Number of neighbors (default 10).
#' @param exclude Optional logical vector flagging rows of \code{ref} to exclude
#'   (e.g., the case itself, to avoid data leakage).
#' @return Numeric vector of ages.
#' @export
fidb_neighbors <- function(rdt, ref, k = 10, exclude = NULL) {
  if (!is.null(exclude)) ref <- ref[!exclude, , drop = FALSE]
  o <- order(abs(ref$rdt - rdt))
  ref$age[o[seq_len(min(k, nrow(ref)))]]
}

#' Hypothesis-specific Bayesian updating with likelihood ratios
#'
#' For each hypothesis \eqn{H_i} and each source \eqn{E_j}, the likelihood ratio
#' is approximated as \eqn{LR_{ij} = 1 / P(E_j|\bar H_i)} with
#' \eqn{P(E_j|\bar H_i) = 1 - P(E_j|H_i)}, i.e., assuming
#' \eqn{P(E_j|H_i) \approx 1} (Parra et al., 2026). LRs of the included sources
#' are multiplied (assuming conditional independence), prior odds are updated,
#' and odds are converted back to probabilities. Each hypothesis is updated
#' against its own complement, so posterior probabilities need not sum to 1.
#'
#' @param prior Named vector of prior hypothesis probabilities.
#' @param evidence A matrix (sources in rows, hypotheses in columns) or a named
#'   list of vectors of \eqn{P(E_j|H_i)}.
#' @param include Logical or character vector selecting the sources multiplied
#'   into the LR (default: all). Sources that share measurements with the
#'   baseline or with each other can be left out of the product.
#' @param cap Upper bound applied to \eqn{P(E_j|H_i)} to avoid infinite LRs
#'   (default 0.9999).
#' @return A list with \code{lr_source} (matrix of individual LRs), \code{lr}
#'   (product per hypothesis), \code{prior_odds}, \code{post_odds}, and
#'   \code{posterior}.
#' @export
update_hypotheses <- function(prior, evidence, include = NULL, cap = 0.9999) {
  E <- if (is.list(evidence)) do.call(rbind, evidence) else as.matrix(evidence)
  if (is.null(include)) include <- rep(TRUE, nrow(E))
  if (is.character(include)) include <- rownames(E) %in% include
  lr_src <- 1 / (1 - pmin(E, cap))
  lr <- apply(lr_src[include, , drop = FALSE], 2, prod)
  po <- prior / (1 - prior)
  post_odds <- po * lr
  list(lr_source = lr_src, included = stats::setNames(include, rownames(E)),
       lr = lr, prior = prior, prior_odds = po, post_odds = post_odds,
       posterior = post_odds / (1 + post_odds))
}
