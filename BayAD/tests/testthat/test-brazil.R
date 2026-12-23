case <- read.csv(system.file("extdata", "brazil_case.csv", package = "BayAD"))
E <- as.matrix(case[, c("p_H1", "p_H2", "p_H3")]); rownames(E) <- case$source
prior <- c(0.1819, 0.5611, 0.2570)

test_that("hypothesis probabilities are conditional on age >= 20 and sum to 1", {
  p <- hypothesis_probs(log(43.07), 0.2299)
  expect_equal(sum(p), 1)
  lt35 <- pnorm(log(35), log(43.07), 0.2299)
  lt20 <- pnorm(log(20), log(43.07), 0.2299)
  expect_equal(unname(p[1]), (lt35 - lt20) / (1 - lt20))
})

test_that("interval evidence reproduces Table 1", {
  expect_equal(round(as.numeric(evidence_interval(21, 46)), 3), c(0.576, 0.402, 0.005))
  expect_equal(round(as.numeric(evidence_interval(36, 48)), 3), c(0.011, 0.984, 0.004))
  expect_equal(round(as.numeric(evidence_interval(26.5, 55.1)), 3), c(0.211, 0.683, 0.104))
})

test_that("updating reproduces the hypothesis-specific LRs", {
  up <- update_hypotheses(prior, E)
  expect_equal(round(unname(up$lr), 2), c(65.61, 1302.94, 1.62))
  expect_equal(round(unname(up$posterior), 2), c(0.94, 1.00, 0.36))
})

test_that("integration reproduces the final estimate and LRs", {
  r <- bayad(evidence = E, prior = prior,
             baseline = list(mean_log = log(43.07), sd_log = 0.2299),
             cond_ages = c(26.76, 42.35, 46.02), lr_initial = 2099.2)
  expect_equal(round(r$gmm$estimate, 1), 35.6)
  expect_equal(r$lr_evidence, 594.5, tolerance = 1e-3)
  expect_equal(signif(r$lr_final, 3), 1.25e6)
  expect_equal(round(r$gmm$intervals["80%", ], 1), c(lower = 25.6, upper = 48.9))
})

test_that("upper-interval conditional age matches the published value", {
  ca <- conditional_ages(log(43.07), 0.2299, c(0.9358, 0.9994, 0.3591))
  expect_equal(round(unname(ca[3]), 1), 46.0)
})

test_that("model fitting recovers simulated coefficients", {
  set.seed(42)
  rdt <- runif(2000, 0, 12)
  age <- exp(2.86 + 0.56 * log(rdt + 1) + rnorm(2000, 0, 0.23))
  m <- fit_bayad_model(age, rdt)
  expect_equal(unname(m$mu1), c(2.86, 0.56), tolerance = 0.03)
  expect_true(m$sigma > 0.19 && m$sigma < 0.24)  # trimmed samples reduce residual SD
})
