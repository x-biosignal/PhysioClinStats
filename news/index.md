# Changelog

## PhysioClinStats 0.4.0

- [`timeToMilestone()`](https://x-biosignal.github.io/PhysioClinStats/reference/timeToMilestone.md)
  now excludes visits beyond the inclusive `censor_at` cutoff.
  Previously an event after the cutoff still counted and a non-attainer
  could be credited with unobserved follow-up. Censoring now uses the
  last evaluable visit in the window. Subjects with none have missing
  time and event status.

- [`milestoneHazard()`](https://x-biosignal.github.io/PhysioClinStats/reference/milestoneHazard.md)
  treats numeric codes as categories and uses the first observed factor
  level in level order as the reference, independently of global
  contrasts. The result identifies each comparison. Use
  [`coxModel()`](https://x-biosignal.github.io/PhysioClinStats/reference/coxModel.md)
  for a continuous score. Duplicate subject IDs after a join are
  rejected.

- [`survivalFit()`](https://x-biosignal.github.io/PhysioClinStats/reference/survivalFit.md)
  reports quartile confidence limits and retains a single stratum’s
  label. Named-column survival models reject mixed event codes, invalid
  confidence levels and negative follow-up times.

- [`analyseEstimand()`](https://x-biosignal.github.io/PhysioClinStats/reference/analyseEstimand.md)
  supports fixed sensitivity shifts by treatment and visit through
  `delta`. It reports the number of imputed responses per cell and
  refits each completed data set before pooling. The first arm and visit
  remain the references under custom R contrast options.

- Incomplete analyses now require at least two imputations in
  [`analyseEstimand()`](https://x-biosignal.github.io/PhysioClinStats/reference/analyseEstimand.md).
  [`multipleImputation()`](https://x-biosignal.github.io/PhysioClinStats/reference/multipleImputation.md)
  rejects unknown predictor names and fractional imputation counts.

- [`analyseEstimand()`](https://x-biosignal.github.io/PhysioClinStats/reference/analyseEstimand.md)
  preserves the treatment and visit order and checks subject-visit keys
  before imputation. The random stream now advances across treatment
  arms, and complete data are fitted once.

- [`poolEstimates()`](https://x-biosignal.github.io/PhysioClinStats/reference/poolEstimates.md)
  preserves coefficient-specific MMRM degrees of freedom.
  [`fitMMRM()`](https://x-biosignal.github.io/PhysioClinStats/reference/fitMMRM.md)
  and
  [`analyseEstimand()`](https://x-biosignal.github.io/PhysioClinStats/reference/analyseEstimand.md)
  also support the optional `df = "kenward-roger-linear"` covariance
  adjustment.

- [`estimatedMarginalMeans()`](https://x-biosignal.github.io/PhysioClinStats/reference/estimatedMarginalMeans.md)
  and
  [`pairwiseContrasts()`](https://x-biosignal.github.io/PhysioClinStats/reference/pairwiseContrasts.md)
  return contrast confidence limits with the requested confidence level
  and adjustment.

- [`scedNAP()`](https://x-biosignal.github.io/PhysioClinStats/reference/scedNAP.md)
  computes the estimate and unbiased variance from ranks and tie counts.
  Memory grows with the total number of observations, and pair counts
  can exceed the 32-bit integer limit.

## PhysioClinStats 0.3.1

### Documentation

- A vignette carries one task end to end on synthetic or bundled data,
  offline, and is built and run by `R CMD check`.
- Runnable `@examples` added or corrected across 3 help pages. Each runs
  offline in seconds, writes nothing outside
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html), and is executed
  by `R CMD check`; anything needing a device, a download or an optional
  backend is fenced with the reason stated.
- The README’s quick start runs as written: it attaches the package,
  builds its own inputs, and uses only hard dependencies.

## PhysioClinStats 0.3.0

- [`doseResponse()`](https://x-biosignal.github.io/PhysioClinStats/reference/doseResponse.md):
  therapy dose-response model relating a continuous/ordinal dose
  (hours/repetitions/sessions) to an outcome or change-from-baseline,
  with confounder adjustment, optional subject random intercepts (via
  [`fitMixedModel()`](https://x-biosignal.github.io/PhysioClinStats/reference/fitMixedModel.md)),
  and linear / log / natural-spline / Emax dose forms. Returns an
  `AnalysisResult` with the dose effect, a predicted dose-response curve
  and the coefficient table. Honest scope: every coefficient is
  estimated from the data (no hard-coded slope), associational unless
  dose was randomised.

## PhysioClinStats 0.2.1

- Relaxed the two LAPACK-derived medsens sensitivity-curve comparisons
  (acme_control/d0, ade_control/z0) in the pinned mediation fixture test
  from 1e-12 to 1e-8. These curves are RNG-invariant analytic functions
  computed through matrix/QR operations and drift by up to ~2.1e-10
  relative across BLAS/LAPACK implementations (measured OpenBLAS vs
  reference LAPACK); the fixture was pinned under reference LAPACK.
  RNG-reproduced quantities keep 1e-12. Fixes the r-universe
  binary-check failure.

## PhysioClinStats 0.2.0

### Cross-tool validation

- Added strict offline parity fixtures for uncertainty, SCED,
  mixed/MMRM, survival, recovery, imputation, and causal inference. The
  gate rejects missing or mutated fixtures, stale surface inventory,
  direction drift, unexpected warnings, and unexecuted required rows.
- Added deterministic publication CSV, JSON, and Markdown tables plus an
  independent 100-row and 100-mutation audit.

### Causal-inference workflows

- Added
  [`causalMediation()`](https://x-biosignal.github.io/PhysioClinStats/reference/causalMediation.md),
  a guarded
  [`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html)
  workflow that verifies retained model rows, preserves the caller’s RNG
  state, reports control, treated, and average ACME/ADE estimates, and
  records supported `medsens()` diagnostics.
- Added
  [`targetTrialProtocol()`](https://x-biosignal.github.io/PhysioClinStats/reference/targetTrialProtocol.md)
  for explicit seven-component target-trial declarations with a separate
  time-zero rule and provenance representations for static and dynamic
  strategies.
- Added
  [`targetTrialEmulate()`](https://x-biosignal.github.io/PhysioClinStats/reference/targetTrialEmulate.md)
  for intention-to-treat and per-protocol clone-censor-weight analyses
  of long person-period data. Raw and truncated weights, censor reasons,
  positivity and balance diagnostics, and clone-clustered robust
  uncertainty are retained in the result.
- Added guarded WeightIt and ipw parity paths for binary baseline IPTW.
- Added pinned offline backend fixtures and a 100-seed independent
  numerical validation with deliberate future-information,
  cumulative-product-grouping, and treatment-coding mutations.

These workflows estimate contrasts only under their stated consistency,
exchangeability, positivity, time-zero, and model assumptions. They do
not turn observational data into a randomized trial or prove a
biological mechanism.

## PhysioClinStats 0.1.0

Initial release of PhysioClinStats as a standalone package in the
x-biosignal ecosystem. This package provides the clinical inference
layer for rehabilitation and physiological signal studies, with heavy
modelling backends kept as optional, guarded dependencies.

### New Features

- Optional-backend detection and guarding for the clinical inference
  engine. Modelling packages are loaded only when present, so the
  package installs and loads without pulling in heavy dependencies.
  - [`clinStatsBackends()`](https://x-biosignal.github.io/PhysioClinStats/reference/clinStatsBackends.md)
    reports availability of the optional modelling backends (`mmrm`,
    `emmeans`, `lme4`, and `SingleCaseES`) as a named logical vector,
    letting callers check support before running an analysis.
  - [`requireBackend()`](https://x-biosignal.github.io/PhysioClinStats/reference/requireBackend.md)
    asserts that a named optional backend is installed and otherwise
    stops early with an actionable install message.

### Documentation

- Package-level documentation describing the intended scope:
  mixed-effects / MMRM longitudinal models, single-case (N-of-1)
  designs, estimands with multiple imputation, and per-estimate
  uncertainty.
