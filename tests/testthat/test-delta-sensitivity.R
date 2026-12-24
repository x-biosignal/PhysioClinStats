test_that("sensitivity shifts match unique labels and leave unlisted cells at zero", {
  shifts <- function(x) .estimand_delta(x, c("control", "active"), c("1", "2", "10"))
  delta <- matrix(c(-2, 1, 3, 0), 2, dimnames = list(c("active", "control"), c("10", "2")))
  expected <- matrix(c(0, 0, 0, 3, 1, -2), 2,
                     dimnames = list(c("control", "active"), c("1", "2", "10")))
  expect_equal(shifts(delta), expected)
  expect_equal(shifts(NULL), expected * 0)
  for (bad in list(1, unname(delta), delta[c(1, 1), ], delta[, c(1, 1)],
                   replace(delta, 1, Inf), replace(delta, 2, NA_real_),
                   matrix(1, dimnames = list("active", "3")),
                   matrix(2, dimnames = list("unknown", "2")))) {
    expect_error(shifts(bad), "delta")
  }
})

test_that("only imputed responses shift and contrasts are independent of options", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mmrm")
  set.seed(820)
  x <- rnorm(40)
  y <- x + rnorm(40)
  y[c(1:4, 21:26)] <- NA
  d <- data.frame(id = rep(seq_along(x), 2),
                  arm = factor(rep(c("usual", "active"), each = 20),
                               levels = c("usual", "active")),
                  time = rep(c(2, 10), each = 40), y = c(x, y))
  e <- defineEstimand("active vs usual", "simulated", "mean change")
  run <- function(dat, delta = NULL, m = 4) {
    analyseEstimand(dat, e, "y", "arm", "time", "id", m = m, seed = 96,
                     df = "kenward-roger-linear", delta = delta)
  }
  expect_error(run(d, m = 1), "at least two")
  base <- run(d)
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old), add = TRUE)
  delta <- matrix(c(2, -1, 10, 20), 2,
                  dimnames = list(c("active", "usual"), c("10", "2")))
  reversed <- d[rev(which(!is.na(d$y))), ]
  expect_equal(run(reversed, delta * 0)@result$pooled, base@result$pooled, tolerance = 1e-8)
  alt <- run(reversed, delta)
  expect_equal(unname(alt@parameters$n_imputed), matrix(c(0, 0, 4, 6), 2))
  expect_equal(alt@parameters$delta, delta[2:1, 2:1])
  effect <- function(fit) {
    z <- fit@result$pooled
    z[z$term == ".trtactive:.time10", ]
  }
  expect_equal(effect(alt)$estimate - effect(base)$estimate, (6 * 2 + 4) / 20,
               tolerance = 1e-6)
  expect_false(isTRUE(all.equal(effect(alt)$std.error, effect(base)$std.error)))
  expect_equal(run(d[d$time == 2 | !is.na(d$y), ], delta)@result$pooled,
               alt@result$pooled, tolerance = 1e-8)
  d$y[is.na(d$y)] <- 0
  expect_equal(run(d, delta, m = 1)@result$pooled, run(d)@result$pooled)
})

test_that("misspelled covariates cannot silently remove an imputation predictor", {
  skip_if_not_installed("mice")
  expect_error(multipleImputation(mice::nhanes, predictors = c("age", "bmii")), "predictors")
  expect_error(multipleImputation(mice::nhanes, m = 1.5), "positive integer")
  imp <- multipleImputation(mice::nhanes, predictors = "age", m = 2L, seed = 178)
  expect_equal(unname(imp$predictorMatrix["bmi", ]), c(1, 0, 0, 0))
})
