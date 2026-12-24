test_that("each named variance follows its coefficient on both axes", {
  terms <- c("effect", "intercept")
  V <- diag(c(0.01, 4))
  dimnames(V) <- list(terms, terms)
  for (i in list(1:2, 2:1)) for (j in list(1:2, 2:1)) {
    expect_equal(.pool_variances(V[i, j], terms), c(0.01, 4))
  }
  expect_equal(.pool_variances(unname(V), terms), c(0.01, 4))
  expect_error(.pool_variances(V[, 1, drop = FALSE], terms), "variance")
  colnames(V) <- rev(c("effect", "other"))
  expect_error(.pool_variances(V, terms), "match")
  colnames(V) <- c("effect", "effect")
  expect_error(.pool_variances(V, terms), "unique")
  colnames(V) <- NULL
  expect_error(.pool_variances(V, terms), "non-empty")
})

test_that("pooled effects and uncertainty survive permuted input tables", {
  d <- data.frame(term = c("a", "b"), estimate = c(1, 5), std.error = c(0.1, 2))
  other <- transform(d, estimate = c(1.2, 5.5))
  result <- function(x) poolEstimates(list(d, x))@result$estimates
  reordered <- result(other[2:1, ])
  expect_equal(reordered, result(other))
  expect_equal(reordered$estimate, c(1.1, 5.25))
  expect_equal(reordered$std.error, sqrt(c(0.01, 4) + 1.5 * c(0.02, 0.125)))
  expect_error(result(transform(other, term = c("a", "c"))), "same coefficient")
  expect_error(result(transform(other, term = "a")), "unique")
  expect_error(result(transform(other, term = c("a", NA))), "non-empty")
})
