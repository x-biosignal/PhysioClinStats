# Hazard ratio for attaining a milestone

Fits a Cox model for the time-to-milestone endpoint against a grouping
variable and returns the group hazard ratio - the relative rate of
attaining the milestone - with its confidence interval.

## Usage

``` r
milestoneHazard(milestone, group, conf_level = 0.95)
```

## Arguments

- milestone:

  A time-to-milestone data.frame from
  [`timeToMilestone()`](https://x-biosignal.github.io/PhysioClinStats/reference/timeToMilestone.md)
  (columns `time`, `event`), joined with the grouping variable.

- group:

  Name of a categorical grouping column. Numeric codes are categories.
  The first observed factor level (in factor level order) is the
  reference. Other inputs use the default level order of
  [`factor()`](https://rdrr.io/r/base/factor.html). For a continuous
  predictor use
  [`coxModel()`](https://x-biosignal.github.io/PhysioClinStats/reference/coxModel.md)
  instead.

- conf_level:

  Confidence level (default 0.95).

## Value

An `AnalysisResult` (`type = "milestone_hazard"`) as
[`coxModel()`](https://x-biosignal.github.io/PhysioClinStats/reference/coxModel.md),
with the compared levels and reference in `result$coefficients`. A ratio
above one means faster attainment in the compared group.

## See also

[`timeToMilestone()`](https://x-biosignal.github.io/PhysioClinStats/reference/timeToMilestone.md),
[`coxModel()`](https://x-biosignal.github.io/PhysioClinStats/reference/coxModel.md)
