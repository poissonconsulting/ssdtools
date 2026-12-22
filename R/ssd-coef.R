# Copyright 2015-2023 Province of British Columbia
# Copyright 2021 Environment and Climate Change Canada
# Copyright 2023-2024 Australian Government Department of Climate Change,
# Energy, the Environment and Water
#
#    Licensed under the Apache License, Version 2.0 (the "License");
#    you may not use this file except in compliance with the License.
#    You may obtain a copy of the License at
#
#       https://www.apache.org/licenses/LICENSE-2.0
#
#    Unless required by applicable law or agreed to in writing, software
#    distributed under the License is distributed on an "AS IS" BASIS,
#    WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#    See the License for the specific language governing permissions and
#    limitations under the License.
#' Coefficients
#'
#' Gets a tibble of the parameter estimates (est) and standard errors (se)
#' by the terms (term) and distributions (dist), rounded for reporting.
#'
#' By default each standard error is rounded to two significant figures
#' and its estimate to the decimal place of the second significant figure
#' of the rounded standard error.
#' An estimate without a standard error is rounded to three significant
#' figures, counted for a mixture proportion (`pmix`) from the nearer of
#' 0 and 1.
#'
#' The unrounded values are also available from
#' [`tidy.fitdists()`] and [`coef.fitdists()`].
#'
#' @inheritParams params
#' @param round A flag specifying whether to round the estimates and standard
#'   errors for reporting.
#' @return A tibble of the estimates and standard errors.
#' @seealso [`tidy.fitdists()`], [`coef.fitdists()`], and [`ssd_gof()`]
#' @export
#' @examples
#' fits <- ssd_fit_dists(ssddata::ccme_boron)
#' ssd_coef(fits)
#' ssd_coef(fits, round = FALSE)
ssd_coef <- function(x, ...) {
  UseMethod("ssd_coef")
}

#' @describeIn ssd_coef Coefficients
#' @export
ssd_coef.fitdists <- function(x, ..., round = TRUE) {
  chk_unused(...)
  tidy(x, round = round)
}

round_coef <- function(x) {
  bound <- rep(Inf, nrow(x))
  bound[x$term == "pmix"] <- 1
  se <- round_half_even(x$se, one_signif_digits(x$se) + 1)
  digits <- one_signif_digits(se) + 1
  no_se <- is.na(digits)
  digits[no_se] <- one_signif_digits(x$est[no_se], bound[no_se]) + 2
  x$est <- round_half_even(x$est, digits)
  x$se <- se
  x
}
