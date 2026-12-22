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
#' Format a Table of Rounded Estimates
#'
#' Rounds the estimates, standard errors (SE) and confidence limits in a
#' table of hazard concentrations, hazard proportions, or coefficients and
#' returns them as strings that retain their significant trailing zeros.
#'
#' The table can be the output of [ssd_hc()], [ssd_hp()],
#' [predict()][predict.fitdists()], [ssd_hc_bcanz()], or [ssd_hp_bcanz()],
#' which have `est`, `se`, `lcl`, and `ucl` columns, or of [ssd_coef()],
#' [tidy()][tidy.fitdists()], or [coef()][coef.fitdists()], which have `term`,
#' `est`, and `se` columns.
#' The values are rounded in the same way as by the function that produced
#' the table when its `round` argument is `TRUE`.
#' They can be unrounded or already rounded, as rounding a rounded value
#' does not change it.
#'
#' The strings are for reporting, in a table for example.
#' Calculations should be performed on the unrounded values.
#'
#' @param x A data frame of hazard concentrations, hazard proportions, or
#'   coefficients.
#' @param ... Unused.
#' @param bound A positive number of the upper bound of the estimates (or
#'   NULL).
#'   By default 1 for hazard proportions and `Inf` for hazard
#'   concentrations.
#'   Set `bound = 100` for hazard percentages.
#'   It is ignored for coefficients.
#' @return The data frame with the `est`, `se`, and, where present, `lcl` and
#'   `ucl` columns as character vectors.
#' @seealso [ssd_format()] and [ssd_round()]
#' @export
#' @examples
#' fits <- ssd_fit_dists(ssddata::ccme_boron)
#' set.seed(99)
#' hc <- ssd_hc(fits, proportion = c(0.05, 0.2), ci = TRUE, nboot = 100)
#' ssd_format_table(hc)[c("proportion", "est", "se", "lcl", "ucl")]
#'
#' ssd_format_table(ssd_coef(fits))
ssd_format_table <- function(x, ..., bound = NULL) {
  chk_s3_class(x, "data.frame")
  chk_unused(...)
  chk_null_or(bound, vld = vld_number)

  if (all(c("term", "est", "se") %in% names(x))) {
    return(format_coef(x))
  }
  if (!all(c("est", "se", "lcl", "ucl") %in% names(x))) {
    abort_chk(
      "`x` must have columns 'est', 'se', 'lcl', and 'ucl' or ",
      "columns 'term', 'est', and 'se'."
    )
  }
  if (is.null(bound)) {
    bound <- if ("conc" %in% names(x)) 1 else Inf
  }
  chk_gt(bound, 0)
  if (any(x$est > bound, na.rm = TRUE)) {
    abort_chk("The estimates must not be greater than `bound` (", bound, ").")
  }
  format_hcp(x, bound)
}

format_places <- function(x, places) {
  formatted <- as.character(x)
  ok <- !is.na(places) & is.finite(x)
  formatted[ok] <- sprintf("%.*f", pmax(places[ok], 0), x[ok])
  formatted
}

# The decimal places are taken from the rounded values so that a value
# that gains a digit when rounded, such as 0.096 to 0.1, is not given an
# extra zero.
format_hcp <- function(x, bound = Inf) {
  x <- round_hcp(x, bound)
  places <- round_digits(x$est, x$se, bound)
  se_places <- one_signif_digits(x$se)
  on_bound <- bound_distance(x$est, bound) == 0 & is.finite(x$se) & x$se > 0
  limit_places <- places
  limit_places[on_bound %in% TRUE] <- se_places[on_bound %in% TRUE]
  for (cl in c("lcl", "ucl")) {
    cl_places <- pmax(
      limit_places,
      one_signif_digits(x[[cl]], bound),
      na.rm = TRUE
    )
    cl_places[is.na(limit_places)] <- NA
    x[[cl]] <- format_places(x[[cl]], cl_places)
  }
  x$est <- format_places(x$est, places)
  x$se <- format_places(x$se, se_places)
  x
}

format_coef <- function(x) {
  x <- round_coef(x)
  bound <- rep(Inf, nrow(x))
  bound[x$term == "pmix"] <- 1
  se_places <- one_signif_digits(x$se) + 1
  places <- se_places
  no_se <- is.na(places)
  places[no_se] <- one_signif_digits(x$est[no_se], bound[no_se]) + 2
  x$est <- format_places(x$est, places)
  x$se <- format_places(x$se, se_places)
  x
}
