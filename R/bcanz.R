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

#' BCANZ Distributions
#'
#' Gets a character vector of the names of the distributions
#' adopted by BC, Canada, Australia and New Zealand for official guidelines.
#'
#' @inheritParams params
#' @return A unique, sorted character vector of the distributions.
#' @seealso [`ssd_dists()`]
#' @family dists BCANZ
#' @export
#'
#' @examples
#' ssd_dists_bcanz()
#' ssd_dists_bcanz(npars = 2)
ssd_dists_bcanz <- function(npars = c(2L, 5L)) {
  chk_whole_numeric(npars)
  chk_not_any_na(npars)
  chk_unique(npars)
  check_dim(npars, values = 1:2)
  chk_subset(npars, c(2L, 5L))

  ssd_dists(bcanz = TRUE, npars = npars)
}

#' Fit BCANZ Distributions
#'
#' Fits distributions using settings adopted by
#' BC, Canada, Australia and New Zealand for official guidelines.
#'
#' @inheritParams params
#' @param rescale A flag specifying whether to leave the values unchanged (FALSE) or to rescale concentration values by dividing by the geometric mean of the minimum and maximum positive finite values (TRUE).
#' @return An object of class fitdists.
#' @seealso [`ssd_fit_dists()`]
#' @family BCANZ
#' @export
#' @examples
#' ssd_fit_bcanz(ssddata::ccme_boron)
ssd_fit_bcanz <- function(
  data,
  left = "Conc",
  ...,
  dists = ssd_dists_bcanz(),
  rescale = FALSE,
  silent = FALSE
) {
  chk_data(data)
  chk_unused(...)
  chk_subset(dists, ssd_dists_bcanz())
  chk_flag(rescale)
  chk_flag(silent)

  ssd_fit_dists(
    data,
    left = left,
    right = left,
    weight = NULL,
    dists = dists,
    nrow = 6L,
    rescale = rescale,
    reweight = FALSE,
    computable = FALSE,
    at_boundary_ok = TRUE,
    all_dists = FALSE,
    min_pmix = ssd_min_pmix(nrow(data)),
    range_shape1 = c(0.05, 20),
    range_shape2 = c(0.05, 20),
    control = list(),
    silent = silent
  )
}

#' BCANZ Hazard Concentrations
#'
#' Gets hazard concentrations with confidence intervals that protect
#' 1, 5, 10 and 20% of species using settings adopted by
#' BC, Canada, Australia and New Zealand for official guidelines.
#' This function can take several minutes to run with recommended 10,000 iterations.
#'
#' By default the estimates are rounded for reporting from their standard
#' errors.
#' Without confidence intervals (`ci = FALSE`) the standard errors come from
#' 100 bootstrap samples, so an estimate can differ by one decimal place from
#' the one rounded with confidence intervals.
#' Values reported as final should be taken with `ci = TRUE`, and
#' calculations should use `round = FALSE`.
#'
#' A message is given when rounding makes the estimates for two adjacent
#' proportions equal.
#' The values are left unchanged as the ANZG guidance leaves the resolution
#' to the jurisdiction.
#'
#' @inheritParams params
#' @param round A flag specifying whether to round the estimates, standard
#'   errors and confidence limits for reporting (see [ssd_round()]).
#'   When `ci = FALSE` only the estimates are rounded, using standard errors
#'   from 100 bootstrap samples that are generated with a fixed seed and not
#'   returned.
#' @return A tibble of corresponding hazard concentrations.
#' @seealso [`ssd_hc()`].
#' @family BCANZ
#' @export
#' @examples
#' fits <- ssd_fit_bcanz(ssddata::ccme_boron)
#' ssd_hc_bcanz(fits, nboot = 100)
#' ssd_hc_bcanz(fits, ci = TRUE, nboot = 100)
ssd_hc_bcanz <- function(
  x,
  proportion = c(0.01, 0.05, 0.1, 0.2),
  ...,
  average = TRUE,
  ci = FALSE,
  nboot = 10000,
  min_pboot = 0.8,
  round = TRUE
) {
  chk_unused(...)
  chk_flag(ci)
  chk_flag(round)
  hc_fun <- function(ci, nboot, round) {
    ssd_hc(
      x,
      proportion = proportion,
      average = average,
      ci = ci,
      level = 0.95,
      nboot = nboot,
      min_pboot = min_pboot,
      est_method = "multi",
      ci_method = "weighted_samples",
      parametric = TRUE,
      delta = 9.21,
      samples = FALSE,
      save_to = NULL,
      control = NULL,
      round = round
    )
  }
  hc <- hc_fun(ci = ci, nboot = nboot, round = round && ci)
  if (round && !ci) {
    hc <- round_no_ci(hc, hc_fun)
  }
  if (round) {
    msg_tied_hc(hc)
  }
  hc
}

msg_tied_hc <- function(hc) {
  hc <- hc[!is.na(hc$est), c("proportion", "est")]
  hc <- hc[order(hc$proportion), ]
  tied <- which(diff(hc$est) == 0)
  if (!length(tied)) {
    return(invisible())
  }
  pairs <- paste(hc$proportion[tied], "and", hc$proportion[tied + 1])
  msg(
    "The estimates for proportions ",
    cc(pairs, conj = ", and ", brac = ""),
    " are equal after rounding."
  )
}

#' BCANZ Hazard Proportion
#'
#' Gets  proportion of species affected at specified concentration(s)
#' using settings adopted by BC, Canada, Australia and New Zealand for official guidelines.
#' This function can take several minutes to run with recommended 10,000 iterations.
#'
#' By default the estimates are rounded for reporting from their standard
#' errors.
#' Without confidence intervals (`ci = FALSE`) the standard errors come from
#' 100 bootstrap samples, so an estimate can differ by one decimal place from
#' the one rounded with confidence intervals.
#' Values reported as final should be taken with `ci = TRUE`, and
#' calculations should use `round = FALSE`.
#'
#' @inheritParams ssd_hp
#' @inheritParams params
#' @param round A flag specifying whether to round the estimates, standard
#'   errors and confidence limits for reporting (see [ssd_round()]).
#'   When `ci = FALSE` only the estimates are rounded, using standard errors
#'   from 100 bootstrap samples that are generated with a fixed seed and not
#'   returned.
#' @return A tibble of corresponding hazard concentrations.
#' @seealso [`ssd_hp()`].
#' @family BCANZ
#' @export
#' @examples
#' fits <- ssd_fit_bcanz(ssddata::ccme_boron)
#' ssd_hp_bcanz(fits, nboot = 100)
#' ssd_hp_bcanz(fits, ci = TRUE, nboot = 100)
ssd_hp_bcanz <- function(
  x,
  conc = 1,
  ...,
  average = TRUE,
  ci = FALSE,
  nboot = 10000,
  min_pboot = 0.8,
  proportion = FALSE,
  round = TRUE
) {
  chk_unused(...)

  if (missing(proportion) || isFALSE(proportion)) {
    lifecycle::deprecate_soft(
      "2.3.1",
      I("ssd_hp(proportion = FALSE)"),
      I("ssd_hp(proportion = TRUE)"),
      "Please set the `proportion` argument to `ssd_hp_bcanz()` to be TRUE which will cause it to return hazard proportions instead of percentages then update your downstream code accordingly."
    )
  }
  chk_flag(proportion)
  chk_flag(ci)
  chk_flag(round)

  hp_fun <- function(ci, nboot, round) {
    ssd_hp(
      x,
      conc = conc,
      average = average,
      ci = ci,
      level = 0.95,
      nboot = nboot,
      min_pboot = min_pboot,
      est_method = "multi",
      ci_method = "weighted_samples",
      parametric = TRUE,
      delta = 9.21,
      proportion = proportion,
      samples = FALSE,
      save_to = NULL,
      control = NULL,
      round = round
    )
  }
  hp <- hp_fun(ci = ci, nboot = nboot, round = round && ci)
  if (round && !ci) {
    hp <- round_no_ci(hp, hp_fun, bound = if (proportion) 1 else 100)
  }
  hp
}

# Rounds the estimates when there are no confidence limits using the
# standard errors from a small bootstrap. The seed is fixed so that the
# rounding is reproducible and the random number state is restored.
round_no_ci <- function(hcp, fun, bound = Inf, nboot = 100L, seed = 222L) {
  oseed <- get_random_seed()
  on.exit(
    if (is.null(oseed)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      set_random_seed(oseed)
    }
  )
  set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
  se <- tryCatch(
    suppressMessages(suppressWarnings(
      fun(ci = TRUE, nboot = nboot, round = FALSE)$se
    )),
    error = function(e) NULL
  )
  if (length(se) != nrow(hcp)) {
    se <- rep(NA_real_, nrow(hcp))
  }
  digits <- round_digits(hcp$est, se, bound)
  warn_unrounded(hcp$est, digits, bound)
  hcp$est <- round_half_even(hcp$est, digits)
  hcp
}
