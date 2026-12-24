# Rubin's rules for pooling estimates across multiply-imputed data sets, with
# the Barnard-Rubin (1999) small-sample degrees-of-freedom adjustment - matching
# mice::pool term by term.

.pool_terms <- function(x) {
  x <- as.character(x)
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x)) {
    stop("Coefficient terms must be unique and non-empty.", call. = FALSE)
  }
  x
}

.pool_variances <- function(covariance, terms) {
  if (is.null(covariance) || !identical(dim(covariance), rep(length(terms), 2L))) {
    stop("cannot extract a variance for every coefficient of a fit.", call. = FALSE)
  }
  if (is.null(rownames(covariance)) && is.null(colnames(covariance))) {
    return(diag(covariance))
  }
  # Extract by coefficient on each axis, even when only one axis was reordered.
  axes <- lapply(dimnames(covariance), function(labels) {
    idx <- match(terms, .pool_terms(labels))
    if (anyNA(idx)) stop("Covariance names must match coefficient terms.", call. = FALSE)
    idx
  })
  covariance[cbind(axes[[1]], axes[[2]])]
}

# per-fit (term, estimate, variance, dfcom) from any model with coef()/vcov()
.pool_extract <- function(fit) {
  est <- stats::coef(fit)
  terms <- .pool_terms(names(est))
  covariance <- tryCatch(as.matrix(stats::vcov(fit)), error = function(e) NULL)
  v <- .pool_variances(covariance, terms)
  if (inherits(fit, "mmrm")) {
    # mmrm has no scalar residual df. A normal quantile would ignore its
    # small-sample correction even when the complete-data df are available.
    co <- summary(fit)$coefficients
    dfcom <- co[match(terms, rownames(co)), "df"]
  } else {
    dfcom <- tryCatch(stats::df.residual(fit), error = function(e) NULL)
    if (is.null(dfcom) || !is.finite(dfcom)) dfcom <- Inf
  }
  data.frame(term = names(est), estimate = as.numeric(est),
             variance = as.numeric(v), dfcom = dfcom,
             row.names = NULL, stringsAsFactors = FALSE)
}

# Barnard & Rubin (1999) pooled degrees of freedom, matching mice 3.x's
# single-expression form (no lambda floor; finite at lambda = 0).
.barnard_rubin <- function(m, b, t, dfcom) {
  lambda <- (1 + 1 / m) * b / t
  dfold <- (m - 1) / lambda^2
  if (is.infinite(dfcom)) return(dfold)
  tmp <- (1 - lambda) * (1 + dfcom) * dfcom
  (m - 1) * tmp / ((dfcom + 3) * (m - 1) + lambda^2 * tmp)
}

#' Pool estimates across imputations (Rubin's rules)
#'
#' Combines the coefficient estimates from a list of models fitted to multiply
#' imputed data sets using Rubin's rules with the Barnard-Rubin degrees-of-
#' freedom adjustment. The pooled estimate, total variance, df, confidence
#' interval, and fraction of missing information reproduce \code{mice::pool}.
#'
#' @param fits A list of fitted models (each with \code{coef()} and
#'   \code{vcov()}), or a list of tidy data frames with columns \code{term},
#'   \code{estimate}, and \code{std.error} (and optionally \code{df.residual}).
#'   Terms must be unique. Fits and labelled covariance matrices are aligned
#'   by term. A completely unlabelled matrix must follow coefficient order.
#'   For MMRMs, coefficient-specific complete-data degrees of freedom are
#'   used. When these vary across imputations their arithmetic mean is
#'   used as an approximation in the Barnard-Rubin adjustment.
#' @param conf_level Confidence level for the pooled interval (default 0.95).
#' @return An \code{AnalysisResult} (type \code{"pooled_estimates"}) whose
#'   \code{result$estimates} is a data frame of pooled \code{estimate},
#'   \code{std.error}, \code{df}, \code{statistic}, \code{p.value},
#'   \code{conf.low}, \code{conf.high}, and \code{fmi} per term.
#' @references Rubin 1987; Barnard & Rubin 1999. \code{mice::pool}.
#' @seealso [multipleImputation()], [analyseEstimand()]
#' @export
#' @examples
#' set.seed(1)
#' fits <- lapply(1:5, function(i) lm(mpg ~ hp + wt,
#'   data = mtcars[sample(nrow(mtcars), replace = TRUE), ]))
#' poolEstimates(fits)
poolEstimates <- function(fits, conf_level = 0.95) {
  if (!is.list(fits) || !length(fits)) {
    stop("'fits' must be a non-empty list of fitted models.", call. = FALSE)
  }
  m <- length(fits)
  tidy <- lapply(fits, function(f) {
    if (is.data.frame(f)) {
      miss <- setdiff(c("term", "estimate", "std.error"), names(f))
      if (length(miss)) {
        stop("tidy data frame input is missing required column(s): ",
             paste(miss, collapse = ", "), ".", call. = FALSE)
      }
      f$variance <- f$std.error^2
      f$dfcom <- if (!is.null(f$df.residual)) f$df.residual else Inf
      f[, c("term", "estimate", "variance", "dfcom")]
    } else .pool_extract(f)
  })
  terms <- .pool_terms(tidy[[1]]$term)
  tidy <- lapply(tidy, function(tab) {
    labels <- .pool_terms(tab$term)
    if (!setequal(labels, terms)) {
      stop("all fits must share the same coefficient terms.", call. = FALSE)
    }
    tab[match(terms, labels), , drop = FALSE]
  })

  out <- lapply(seq_along(terms), function(j) {
    qhat <- vapply(tidy, function(t) t$estimate[j], numeric(1))
    u <- vapply(tidy, function(t) t$variance[j], numeric(1))
    df_values <- vapply(tidy, function(t) t$dfcom[j], numeric(1))
    if (any(is.infinite(df_values)) && any(is.finite(df_values))) {
      stop("All fits must provide complete-data degrees of freedom or all omit them.",
           call. = FALSE)
    }
    dfcom <- mean(df_values)
    qbar <- mean(qhat); ubar <- mean(u)
    b <- if (m > 1L) stats::var(qhat) else 0
    tvar <- ubar + (1 + 1 / m) * b
    # an aliased/rank-deficient term (NA coefficient in some fit) gives b = NA;
    # keep it out of the logical guard so it yields an NA row (as mice::pool does)
    df <- if (m == 1L) dfcom
      else if (is.finite(b)) .barnard_rubin(m, b, tvar, dfcom)
      else NA_real_
    riv <- (1 + 1 / m) * b / ubar
    fmi <- (riv + 2 / (df + 3)) / (riv + 1)
    se <- sqrt(tvar)
    tcrit <- stats::qt(1 - (1 - conf_level) / 2, df)
    data.frame(
      term = terms[j], estimate = qbar, std.error = se, df = df,
      statistic = qbar / se, p.value = 2 * stats::pt(-abs(qbar / se), df),
      conf.low = qbar - tcrit * se, conf.high = qbar + tcrit * se,
      fmi = fmi, row.names = NULL, stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out)

  # wrap the table in a list: the AnalysisResult slot coerces `result` with
  # as.list(), which would otherwise flatten a data frame into its columns.
  PhysioExperiment::AnalysisResult(
    type = "pooled_estimates", result = list(estimates = res),
    parameters = list(m = m, conf_level = conf_level),
    estimate = stats::setNames(res$estimate, res$term), method = "rubin_pool")
}

# Construct the subject-by-visit matrix by key. reshape() would take the
# first of duplicate rows, and rebuilding factors from strings can change
# the reference treatment or order visit 10 before visit 2.
.estimand_wide <- function(data, response, treatment, time, subject, covariates) {
  cols <- c(response, treatment, time, subject, covariates)
  if (!is.data.frame(data) || length(cols) != 4L + length(covariates) ||
      anyDuplicated(cols) || !all(cols %in% names(data)) ||
      anyDuplicated(names(data)[names(data) %in% cols])) {
    stop("Specify distinct, unique columns for all analysis variables.", call. = FALSE)
  }
  if (!is.numeric(data[[response]]) || any(is.infinite(data[[response]]))) {
    stop("The response must be numeric with finite observed values.", call. = FALSE)
  }
  if (anyNA(data[[subject]]) || anyNA(data[[time]]) || anyNA(data[[treatment]])) {
    stop("Subject, time and treatment must not be missing.", call. = FALSE)
  }
  id <- droplevels(as.factor(data[[subject]]))
  visit <- droplevels(as.factor(data[[time]]))
  arm <- droplevels(as.factor(data[[treatment]]))
  if (nlevels(arm) < 2L || nlevels(visit) < 2L) {
    stop("At least two treatments and two visits are required.", call. = FALSE)
  }
  if (anyDuplicated(data.frame(id, visit))) {
    stop("Each subject-time combination must be unique.", call. = FALSE)
  }
  first <- match(levels(id), as.character(id))
  owner <- first[as.integer(id)]
  if (any(arm != arm[owner])) {
    stop("Each subject must have a single treatment.", call. = FALSE)
  }
  ycols <- paste0(".y.", seq_len(nlevels(visit)))
  if (any(covariates %in% c(".subj", ".trt", ".time", ".y", ycols))) {
    stop("Covariate names conflict with internal analysis columns.", call. = FALSE)
  }
  wide <- data.frame(.subj = id[first], .trt = arm[first])
  for (cv in covariates) {
    x <- data[[cv]]
    if (any(is.na(x) != is.na(x[owner])) || any(x != x[owner], na.rm = TRUE)) {
      stop("Each subject-level covariate must be constant within subject: ", cv,
           call. = FALSE)
    }
    wide[[cv]] <- x[first]
  }
  y <- matrix(NA_real_, nlevels(id), nlevels(visit))
  y[cbind(as.integer(id), as.integer(visit))] <- data[[response]]
  wide[ycols] <- as.data.frame(y)
  list(wide = wide, visits = levels(visit), ycols = ycols)
}

.estimand_delta <- function(delta, arms, visits) {
  shifts <- matrix(0, length(arms), length(visits), dimnames = list(arms, visits))
  if (is.null(delta)) return(shifts)
  known <- function(x, allowed) {
    length(x) > 0L && !anyNA(x) && all(nzchar(trimws(x))) &&
      !anyDuplicated(x) && all(x %in% allowed)
  }
  if (!is.matrix(delta) || !is.numeric(delta) || any(!is.finite(delta)) ||
      !known(rownames(delta), arms) || !known(colnames(delta), visits)) {
    stop("'delta' must be a finite numeric matrix with unique treatment row ",
         "names and visit column names matching the data.", call. = FALSE)
  }
  shifts[rownames(delta), colnames(delta)] <- delta
  shifts
}

#' Analyse an estimand under multiple imputation for dropout
#'
#' End-to-end analysis of a declared \code{\link{defineEstimand}} estimand:
#' multiply-impute the dropout-missing longitudinal response (in wide form, so
#' the within-subject correlation is respected), fit an MMRM
#' (\code{\link{fitMMRM}}) to each completed data set, and pool the fixed
#' effects with Rubin's rules ([poolEstimates()]). By default, imputation
#' assumes missing at random (MAR). For a sensitivity analysis, specify
#' a fixed departure from MAR for selected treatments and visits.
#'
#' @details After each imputation, add the specified shift to the originally
#'   missing responses in each selected cell, including intermittent missing
#'   values and absent visits. Observed responses and covariates are never
#'   shifted. Each completed data set is refitted before pooling. The shift
#'   is relative to the conditional MAR prediction, in response units. It
#'   cannot be identified from observed data. Intervals condition on the
#'   chosen shifts and do not include uncertainty about those assumptions.
#'   Use the same seed to compare plausible scenarios with the same draws.
#'   This procedure does not implement reference-based imputation.
#'
#' @param data Long-format data (subject x time rows) with the response,
#'   treatment, time, subject, and any (subject-level) covariates. Supply one
#'   numeric response per subject and visit, with a single treatment per
#'   subject. Missing visits and explicit missing responses are imputed.
#'   Factor levels set treatment and visit order; numeric visits are sorted
#'   numerically. Subject identifiers must be unique across treatment arms.
#' @param estimand An \code{"estimand"} from [defineEstimand()].
#' @param response,treatment,time,subject Column names.
#' @param covariates Optional subject-level covariate column names.
#' @param m Number of imputations (default 20). At least two are required
#'   when any analysis value needs imputation.
#' @param method mice method (default \code{"norm"}, appropriate for a
#'   continuous longitudinal response).
#' @param seed Optional integer seed. The random stream starts once and
#'   advances across arms so their imputation draws are not synchronized.
#' @param covariance MMRM covariance structure (default \code{"unstructured"}).
#' @param df Degrees-of-freedom method passed to [fitMMRM()]. The default
#'   is `"kenward-roger"`. For a complete two-visit saturated model with
#'   unstructured covariance, `"kenward-roger-linear"` reproduces the
#'   pooled change-score standard error.
#' @param delta Optional finite numeric matrix with treatment labels as row
#'   names and visit labels as column names. Omitted cells have zero shift.
#'   For example, `matrix(-2, dimnames = list("active", "post"))` assumes
#'   active-arm missing post scores average two units below MAR predictions.
#' @return An \code{AnalysisResult} (type \code{"estimand_analysis"}) carrying
#'   the estimand attributes and pooled fixed effects. The first treatment
#'   and visit are references, so an interaction is a difference in changes.
#'   Complete data are fitted once. `parameters$delta` and
#'   `parameters$n_imputed` record shifts and missing response counts by cell.
#' @references ICH E9(R1); Rubin 1987; Mallinckrodt 2008 (MMRM).
#'   Cro et al. (2020), \doi{10.1002/sim.8569}.
#' @seealso [defineEstimand()], [multipleImputation()], [poolEstimates()]
#' @export
analyseEstimand <- function(data, estimand, response, treatment, time, subject,
                            covariates = NULL, m = 20, method = "norm",
                            seed = NULL, covariance = "unstructured",
                            df = "kenward-roger", delta = NULL) {
  if (!inherits(estimand, "estimand")) {
    stop("'estimand' must come from defineEstimand().", call. = FALSE)
  }
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("analyseEstimand() requires the 'mice' package.", call. = FALSE)
  }
  if (!estimand$strategy %in% c("treatment-policy", "hypothetical")) {
    warning("strategy '", estimand$strategy, "' needs a bespoke imputation ",
            "model; using MAR as the base imputation model.",
            call. = FALSE)
  }
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) ||
      m < 1L || m > .Machine$integer.max || m != floor(m)) {
    stop("'m' must be a positive integer.", call. = FALSE)
  }
  covariance <- match.arg(covariance, names(.mmrm_cov_fun))
  grid <- .estimand_wide(data, response, treatment, time, subject, covariates)
  arms <- split(grid$wide, grid$wide$.trt)
  inputs <- c(covariates, grid$ycols)
  shifts <- .estimand_delta(delta, names(arms), grid$visits)
  if (m < 2L && anyNA(grid$wide[inputs])) {
    stop("Use at least two imputations to estimate between-imputation variance.",
         call. = FALSE)
  }
  missing <- lapply(arms, function(w) is.na(w[grid$ycols]))
  counts <- do.call(rbind, lapply(missing, colSums))
  dimnames(counts) <- dimnames(shifts)
  # Seed once. Restarting the same generator in each arm can cancel
  # between-imputation uncertainty in treatment contrasts.
  if (!is.null(seed)) set.seed(seed)
  imps <- lapply(arms, function(w) {
    if (any(colSums(!is.na(w[grid$ycols])) == 0L)) {
      stop("Every treatment-visit cell needs observed responses.", call. = FALSE)
    }
    if (!anyNA(w[inputs])) return(NULL)
    multipleImputation(w[, inputs, drop = FALSE], method = method, m = m)
  })
  n_fits <- if (all(vapply(imps, is.null, logical(1)))) 1L else m

  fits <- lapply(seq_len(n_fits), function(i) {
    comp <- do.call(rbind, lapply(seq_along(arms), function(j) {
      w <- arms[[j]]
      if (!is.null(imps[[j]])) {
        w[inputs] <- mice::complete(imps[[j]], i)
        for (k in which(shifts[j, ] != 0 & counts[j, ] > 0)) {
          idx <- missing[[j]][, k]
          col <- grid$ycols[k]
          w[[col]][idx] <- w[[col]][idx] + shifts[j, k]
        }
      }
      if (anyNA(w[inputs])) {
        stop("Imputation left missing analysis values.", call. = FALSE)
      }
      if (any(!is.finite(as.matrix(w[grid$ycols])))) {
        stop("Imputed responses must be finite after adjustment.", call. = FALSE)
      }
      w
    }))
    long <- stats::reshape(comp, idvar = ".subj", varying = grid$ycols,
                           v.names = ".y", timevar = ".time",
                           times = grid$visits, direction = "long")
    long$.time <- factor(long$.time, levels = grid$visits)
    stats::contrasts(long$.trt) <- stats::contr.treatment(levels(long$.trt))
    stats::contrasts(long$.time) <- stats::contr.treatment(grid$visits)
    co <- fitMMRM(long, ".y", ".trt", ".time", ".subj", covariates = covariates,
                  covariance = covariance, df = df)@result$coefficients
    data.frame(term = co$term, estimate = co$estimate, std.error = co$std_error,
               df.residual = co$df)
  })
  pooled <- poolEstimates(fits)

  PhysioExperiment::AnalysisResult(
    type = "estimand_analysis",
    result = list(estimand = estimand, pooled = pooled@result$estimates,
                  strategy = estimand$strategy, m = m),
    parameters = list(m = m, method = method, covariance = covariance, df = df,
                      n_fits = n_fits, treatment_levels = levels(grid$wide$.trt),
                      visit_levels = grid$visits, delta = shifts, n_imputed = counts),
    estimand = estimand[c("treatment", "population", "endpoint", "strategy",
                          "summary_measure")],
    method = "mi_mmrm_rubin")
}
