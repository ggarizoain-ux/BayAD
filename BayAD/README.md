# BayAD: Bayesian Age-at-Death estimation and integration of age evidence

`BayAD` implements the Bayesian framework for adult age-at-death estimation
described in Parra et al. (2026, *Forensic Science International* 385:112964)
and extended to the sequential integration of dental and skeletal evidence
in the accompanying manuscript.

## Installation

Copy and paste these two lines into the R console:

```r
install.packages("devtools")
devtools::install_github("[user]/BayAD", dependencies = TRUE, build_vignettes = TRUE)
```

## What it does

| Step | Function | Purpose |
|---|---|---|
| 1 | `fit_bayad_model()`, `bayad_baseline()` | Bayesian regression of ln(age) on ln(RDT + 1) fitted to FIDB data; posterior predictive distribution for a case |
| 2 | `hypothesis_probs()` | Probability of each age interval, **conditional on age ≥ 20 years** |
| 3 | `evidence_interval()`, `fidb_neighbors()`, `evidence_neighbors()` | Express each indicator (or the 10 nearest FIDB neighbors) as P(E \| H) |
| 4 | `update_hypotheses()` | LRs, odds updating, posterior probabilities; choose which sources are multiplied |
| 5 | `conditional_ages()`, `integrate_gmm()` | Gaussian mixture on the log-age scale; point estimate and credible intervals |
| 6 | `bayad()` | Whole workflow, including LR(E)avg and the combined LR |

## Quick example (Brazilian verification case)

```r
library(BayAD)
case <- read.csv(system.file("extdata", "brazil_case.csv", package = "BayAD"))
E <- as.matrix(case[, c("p_H1", "p_H2", "p_H3")]); rownames(E) <- case$source
res <- bayad(evidence = E,
             prior = c(0.1819, 0.5611, 0.2570),
             baseline = list(mean_log = log(43.07), sd_log = 0.2299),
             cond_ages = c(26.76, 42.35, 46.02), lr_initial = 2099.2)
res   # integrated estimate 35.6 years; LR(E)avg 594.5; LR(final) ~ 1.25e6
```

See `vignette("brazilian-case", package = "BayAD")` for every step.

## Correction relative to the earlier workspace

The script distributed with the 2026 paper computed the probability of the first
interval as P(age < 35) rather than P(20 ≤ age < 35 | age ≥ 20). `hypothesis_probs()`
conditions on the minimum adult age, as pointed out during peer review; the
minimum is the first element of `breaks`.

## Main assumptions

* LRᵢⱼ ≈ 1 / P(Eⱼ | not Hᵢ), i.e. P(Eⱼ | Hᵢ) ≈ 1, which can overstate LR magnitude.
* LRs are multiplied under conditional independence; sources sharing measurements
  can be left out of the product via `include`.
* Published phase ranges are approximated by normal distributions; pass `mean`/`sd`
  to `evidence_interval()` when phase-specific statistics are available.

## Data

The Forensic International Dental Database is openly available at
<https://fidb.odontologia.uba.ar/>.

## Citation

Parra RC, et al. Refinement of the Bayesian probabilistic framework for forensic adult
age-at-death estimation using dentin translucency in intact single-rooted teeth.
Forensic Sci Int. 2026;385:112964. https://doi.org/10.1016/j.forsciint.2026.112964

## License

MIT
