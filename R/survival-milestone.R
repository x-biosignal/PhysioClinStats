# Time-to-milestone: turn a longitudinal outcome that must cross a clinical
# threshold into a right-censored survival endpoint (event = first crossing,
# censoring = never attained).

#' Derive a time-to-milestone survival endpoint
#'
#' From a long-format longitudinal series, finds for each subject the first time
#' its outcome crosses a clinical `threshold`, producing a right-censored
#' `(time, event)` pair per subject: `event = 1` at the first crossing, or
#' `event = 0` (right-censored) at the last evaluable visit up to and
#' including the cutoff. A missed visit gives no evidence of attainment or
#' continued follow-up. A subject with no evaluable visit in the window has
#' missing time, event and attainment status and is excluded from risk sets.
#'
#' @param data A long-format data.frame with one row per subject-visit.
#' @param id,time,value Column names of the subject id, the visit time and the
#'   outcome value. Supply non-missing identifiers, numeric non-negative
#'   follow-up times and numeric measurements. Subject-visit keys must be
#'   unique. Rows with missing time or measurement do not establish follow-up.
#' @param threshold The clinical milestone value.
#' @param direction `"increase"` (default; the milestone is reaching a value
#'   `>= threshold`) or `"decrease"` (a value `<= threshold`).
#' @param censor_at Optional inclusive upper limit on visit times. Later
#'   visits are ignored even if they cross the threshold. An administrative
#'   cutoff never extends follow-up beyond the last evaluable measurement.
#' @return A data.frame with columns `id`, `time`, `event` (1 attained /
#'   0 censored) and `attained`, in first appearance order. When
#'   `survival` is installed the `"surv"` attribute holds a `Surv` object.
#' @seealso [survivalFit()], [milestoneHazard()]
#' @export
#' @examples
#' d <- data.frame(
#'   id = rep(c("a", "b"), each = 3), time = rep(1:3, 2),
#'   value = c(10, 30, 55, 12, 20, 28))
#' timeToMilestone(d, "id", "time", "value", threshold = 50)
timeToMilestone <- function(data, id, time, value, threshold,
                            direction = c("increase", "decrease"),
                            censor_at = NULL) {
  direction <- match.arg(direction)
  .survivalColumns(data, id, time, value)
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold)) {
    stop("threshold must be a single finite number.", call. = FALSE)
  }
  if (!is.null(censor_at) && (!is.numeric(censor_at) || length(censor_at) != 1L ||
                             !is.finite(censor_at) || censor_at < 0)) {
    stop("censor_at must be one finite non-negative time.", call. = FALSE)
  }
  ids <- data[[id]]
  tv <- data[[time]]
  vv <- data[[value]]
  if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(as.character(ids))))) {
    stop("Each subject must have a non-missing identifier.", call. = FALSE)
  }
  .survivalTime(tv)
  if (!is.numeric(vv) || any(is.infinite(vv))) {
    stop("Measurements must be numeric and finite or missing.", call. = FALSE)
  }
  in_window <- !is.na(tv)
  if (!is.null(censor_at)) in_window <- in_window & tv <= censor_at
  if (anyDuplicated(data.frame(id = ids[in_window], time = tv[in_window]))) {
    stop("Each subject-visit key must be unique.", call. = FALSE)
  }
  subjects <- unique(ids)
  index <- match(ids, subjects)
  usable <- which(in_window & !is.na(vv))
  # Group once, retaining subjects without an evaluable visit in the result.
  visits <- split(usable, factor(index[usable], levels = seq_along(subjects)))
  crossed <- if (direction == "increase") vv >= threshold else vv <= threshold
  event <- vapply(visits, function(rows) {
    if (!length(rows)) return(NA_integer_)
    as.integer(any(crossed[rows]))
  }, integer(1), USE.NAMES = FALSE)
  times <- vapply(visits, function(rows) {
    if (!length(rows)) return(NA_real_)
    hits <- rows[crossed[rows]]
    if (length(hits)) min(tv[hits]) else max(tv[rows])
  }, numeric(1), USE.NAMES = FALSE)
  res <- data.frame(id = subjects, time = times, event = event,
                    attained = as.logical(event), stringsAsFactors = FALSE)
  if (requireNamespace("survival", quietly = TRUE)) {
    attr(res, "surv") <- survival::Surv(res$time, res$attained)
  }
  res
}
