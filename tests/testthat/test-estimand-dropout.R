test_that("the imputation grid uses subject and visit keys and preserves factor order", {
  d <- data.frame(id = c(2, 1, 2), visit = c(1, 1, 10),
                  arm = factor(c("active", "usual", "active"), levels = c("usual", "active")),
                  y = c(2, 1, 3), baseline = c(4, 5, 4))
  grid <- function(x) .estimand_wide(x, "y", "arm", "visit", "id", "baseline")
  g <- grid(d)
  expect_identical(g, grid(d[3:1, ]))
  expect_equal(g$wide$.y.1, c(1, 2))
  expect_equal(g$wide$.y.2, c(NA, 3))
  expect_identical(levels(g$wide$.trt), c("usual", "active"))
  expect_identical(g$visits, c("1", "10"))
  expect_error(grid(rbind(d, d[1, ])), "unique")
  expect_error(grid(transform(d, y = factor(y))), "numeric")
  expect_error(grid(transform(d, arm = c("active", "usual", "usual"))), "single treatment")
  expect_error(grid(transform(d, baseline = c(4, 5, 6))), "constant")
  expect_error(grid(transform(d, visit = c(1, NA, 10))), "missing")
})

test_that("complete visits retain finite df and change-score uncertainty", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mmrm")
  set.seed(17)
  a <- rnorm(10)
  b <- rnorm(14)
  d <- data.frame(id = rep(1:24, 2),
                  arm = factor(rep(c("usual", "active"), c(10, 14)), levels = c("usual", "active")),
                  time = factor(rep(c("pre", "post"), each = 24), levels = c("pre", "post")))
  start <- rnorm(24)
  d$y <- c(start, start + c(a, b))
  e <- defineEstimand("active vs usual", "sim", "change", list(event = "dropout",
                                                              strategy = "hypothetical"))
  r <- analyseEstimand(d, e, "y", "arm", "time", "id", m = 3, seed = 16,
                       df = "kenward-roger-linear")
  expect_identical(r@parameters$n_fits, 1L)
  tab <- r@result$pooled
  z <- tab[tab$term == ".trtactive:.timepost", ]
  ref <- t.test(b, a, var.equal = TRUE)
  expect_equal(z$estimate, mean(b) - mean(a), tolerance = 1e-5)
  expect_equal(z$df, 22, tolerance = 1e-4)
  expect_equal(c(z$conf.low, z$conf.high), as.numeric(ref$conf.int), tolerance = 1e-5)
  fit <- fitMMRM(d, "y", "arm", "time", "id")
  pooled <- poolEstimates(list(fit@result$fit))@result$estimates
  expect_equal(pooled$df, fit@result$coefficients$df)
})

test_that("an arm does not reuse the other arm's imputation draws", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mmrm")
  set.seed(42)
  y <- c(rnorm(20), rnorm(12), rep(NA_real_, 8))
  d <- data.frame(id = rep(1:40, each = 2), time = rep(1:2, 40),
                  arm = rep(c("A", "B"), each = 40), y = c(rbind(y[1:20], y[21:40])))
  e <- defineEstimand("B vs A", "sim", "change", list(event = "dropout",
                                                     strategy = "hypothetical"))
  fit <- function(x) analyseEstimand(x, e, "y", "arm", "time", "id", m = 3,
                                     seed = 21)@result$pooled
  first <- fit(d)
  expect_equal(first, fit(d[nrow(d):1, ]), tolerance = 1e-8)
  z <- first[first$term == ".trtB:.time2", ]
  expect_gt(abs(z$estimate), 1e-5)
  expect_lt(z$df, 38)
  expect_error(fit(transform(d, y = ifelse(arm == "B" & time == 2, NA, y))),
               "observed responses")
})

test_that("pooled intervals do not depend on which imputation comes first", {
  a <- data.frame(term = "x", estimate = 1, std.error = .2, df.residual = 12)
  b <- transform(a, estimate = 1.2, df.residual = 18)
  pool <- function(x, y) poolEstimates(list(x, y))@result$estimates
  expect_equal(pool(a, b), pool(b, a))
  expect_error(pool(a, b[-4]), "degrees of freedom")
})

test_that("contrasts return confidence limits matching their multiplicity adjustment", {
  skip_if_not_installed("emmeans")
  d <- data.frame(arm = factor(rep(c("A", "B", "C"), each = 5)),
                  y = rep(-2:2, 3) + rep(c(0, 2, 4), each = 5))
  fit <- lm(y ~ arm, d)
  tuk <- estimatedMarginalMeans(fit, ~arm, contrasts = "pairwise", level = .9)@result$contrasts
  bon <- pairwiseContrasts(fit, ~arm, adjust = "bonferroni", level = .9)@result$contrasts
  expect_equal(tuk$lower.CL[1], -2 - qtukey(.9, 3, 12)/sqrt(2))
  expect_equal(bon$upper.CL[1], -2 + qt(1 - .1/6, 12))
  expect_true(all(c("t.ratio", "p.value", "lower.CL", "upper.CL") %in% names(bon)))
})
