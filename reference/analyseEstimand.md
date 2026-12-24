# Analyse an estimand under multiple imputation for dropout

End-to-end analysis of a declared
[`defineEstimand`](https://x-biosignal.github.io/PhysioClinStats/reference/defineEstimand.md)
estimand: multiply-impute the dropout-missing longitudinal response (in
wide form, so the within-subject correlation is respected), fit an MMRM
([`fitMMRM`](https://x-biosignal.github.io/PhysioClinStats/reference/fitMMRM.md))
to each completed data set, and pool the fixed effects with Rubin's
rules
([`poolEstimates()`](https://x-biosignal.github.io/PhysioClinStats/reference/poolEstimates.md)).
By default, imputation assumes missing at random (MAR). For a
sensitivity analysis, specify a fixed departure from MAR for selected
treatments and visits.

## Usage

``` r
analyseEstimand(
  data,
  estimand,
  response,
  treatment,
  time,
  subject,
  covariates = NULL,
  m = 20,
  method = "norm",
  seed = NULL,
  covariance = "unstructured",
  df = "kenward-roger",
  delta = NULL
)
```

## Arguments

- data:

  Long-format data (subject x time rows) with the response, treatment,
  time, subject, and any (subject-level) covariates. Supply one numeric
  response per subject and visit, with a single treatment per subject.
  Missing visits and explicit missing responses are imputed. Factor
  levels set treatment and visit order; numeric visits are sorted
  numerically. Subject identifiers must be unique across treatment arms.

- estimand:

  An `"estimand"` from
  [`defineEstimand()`](https://x-biosignal.github.io/PhysioClinStats/reference/defineEstimand.md).

- response, treatment, time, subject:

  Column names.

- covariates:

  Optional subject-level covariate column names.

- m:

  Number of imputations (default 20). At least two are required when any
  analysis value needs imputation.

- method:

  mice method (default `"norm"`, appropriate for a continuous
  longitudinal response).

- seed:

  Optional integer seed. The random stream starts once and advances
  across arms so their imputation draws are not synchronized.

- covariance:

  MMRM covariance structure (default `"unstructured"`).

- df:

  Degrees-of-freedom method passed to
  [`fitMMRM()`](https://x-biosignal.github.io/PhysioClinStats/reference/fitMMRM.md).
  The default is `"kenward-roger"`. For a complete two-visit saturated
  model with unstructured covariance, `"kenward-roger-linear"`
  reproduces the pooled change-score standard error.

- delta:

  Optional finite numeric matrix with treatment labels as row names and
  visit labels as column names. Omitted cells have zero shift. For
  example, `matrix(-2, dimnames = list("active", "post"))` assumes
  active-arm missing post scores average two units below MAR
  predictions.

## Value

An `AnalysisResult` (type `"estimand_analysis"`) carrying the estimand
attributes and pooled fixed effects. The first treatment and visit are
references, so an interaction is a difference in changes. Complete data
are fitted once. `parameters$delta` and `parameters$n_imputed` record
shifts and missing response counts by cell.

## Details

After each imputation, add the specified shift to the originally missing
responses in each selected cell, including intermittent missing values
and absent visits. Observed responses and covariates are never shifted.
Each completed data set is refitted before pooling. The shift is
relative to the conditional MAR prediction, in response units. It cannot
be identified from observed data. Intervals condition on the chosen
shifts and do not include uncertainty about those assumptions. Use the
same seed to compare plausible scenarios with the same draws. This
procedure does not implement reference-based imputation.

## References

ICH E9(R1); Rubin 1987; Mallinckrodt 2008 (MMRM). Cro et al. (2020),
[doi:10.1002/sim.8569](https://doi.org/10.1002/sim.8569) .

## See also

[`defineEstimand()`](https://x-biosignal.github.io/PhysioClinStats/reference/defineEstimand.md),
[`multipleImputation()`](https://x-biosignal.github.io/PhysioClinStats/reference/multipleImputation.md),
[`poolEstimates()`](https://x-biosignal.github.io/PhysioClinStats/reference/poolEstimates.md)
