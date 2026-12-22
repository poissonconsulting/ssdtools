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

#' Round Hazard Concentrations and Proportions
#'
#' Rounds values for reporting using the rule in section 3.7.2 of the
#' Australian and New Zealand method for deriving water quality guideline
#' values for toxicants (Warne et al. 2025) and the Australian and New Zealand
#' Guidelines for Fresh and Marine Water Quality (ANZG) page
#' "Toxicant default guideline values for water quality in aquatic ecosystems"
#' (section "Significant figures and rounding"):
#'
#' - A value is reported to the decimal place of the first significant figure
#'   of its standard error (SE) as reported, that is, after the SE is rounded
#'   to one significant figure.
#' - Where the reported SE is greater than the value, the value is reported to
#'   one significant figure.
#' - A value whose dropped digits are exactly 5 is rounded to the nearest even
#'   digit (Australian Standard AS 2706-2003).
#'   The rule is applied to the decimal representation of the value
#'   so that, for example, 0.15 rounds to 0.2 and 0.25 rounds to 0.2.
#'
#' For values with an upper bound, such as hazard proportions (`bound = 1`) or
#' percentages (`bound = 100`), ssdtools extends the rule by counting the
#' significant figures from the nearer of 0 and `bound`, so that a value close
#' to the bound is not rounded to it.
#'
#' The `digits` argument sets the number of significant figures of the SE that
#' are kept.
#' The default of 1 is the rule above.
#' With `digits = 2` the SE is rounded to two significant figures and the
#' value is reported to the decimal place of the second of them, or to two
#' significant figures where the reported SE is greater than the value.
#' With `digits = "auto"` the number of significant figures depends on the
#' three leading digits of the SE, following the Particle Data Group:
#' two where they are 100 to 354, one where they are 355 to 949, and where
#' they are 950 to 999 the SE is rounded up to 1000 and two are kept.
#' This limits the change due to rounding to about 14% of the SE, compared
#' to up to 50% with `digits = 1`.
#'
#' Values whose SE is missing, zero, or not finite are not rounded and a
#' warning is given.
#' Calculations should be performed on the unrounded values.
#' The returned values are numeric and so do not retain trailing zeros;
#' use [ssd_format()] to get them as strings that do.
#'
#' @param x A numeric vector of values to round.
#' @param se A non-negative numeric vector of the standard errors of `x`
#'   of length 1 or the same length as `x`.
#' @param bound A positive number of the upper bound of `x`.
#'   By default `Inf` (no upper bound).
#' @param digits A positive whole number of the number of significant figures
#'   of the SE to round to, or `"auto"` to choose one or two from the leading
#'   digits of the SE.
#' @return A numeric vector of the rounded values.
#' @references
#'
#' Warne, M.St.J., Batley, G.E., van Dam, R.A., Chapman, J.C., Fox, D.R., Hickey, C.W., Stauber, J.L., and Fisher, R. 2025. Method for deriving Australian and New Zealand water quality guideline values for protecting aquatic ecosystems from toxicants - update of 2018 version. Prepared for the Australian and New Zealand Guidelines for Fresh and Marine Water Quality. Australian and New Zealand Governments and Australian state and territory governments, Canberra, ACT, Australia.
#'
#' @seealso [ssd_format()] and [ssd_hc()]
#' @export
#' @examples
#' ssd_round(5.6738, se = 0.4536)
#' ssd_round(1713, se = 1200)
#' ssd_round(c(7.45, 7.55), se = 0.1)
#'
#' # a hazard proportion close to 1
#' ssd_round(0.9995, se = 0.001)
#' ssd_round(0.9995, se = 0.001, bound = 1)
#'
#' # to the second significant figure of the SE
#' ssd_round(5.6738, se = 0.4536, digits = 2)
#'
#' # one or two significant figures depending on the SE
#' ssd_round(c(5.6738, 5.6738), se = c(0.4536, 0.2536), digits = "auto")
ssd_round <- function(x, se, bound = Inf, digits = 1) {
  chk_numeric(x)
  chk_numeric(se)
  chk_gte(se, 0)
  chk_number(bound)
  chk_gt(bound, 0)
  chk_round_digits(digits)
  if (any(x > bound, na.rm = TRUE)) {
    abort_chk("`x` must not be greater than `bound` (", bound, ").")
  }
  if (!length(se) %in% c(1L, length(x))) {
    abort_chk(
      "`se` must be length 1 or the same length as `x` (",
      length(x),
      ")."
    )
  }
  se <- rep_len(se, length(x))
  places <- round_digits(x, se, bound, digits)
  warn_unrounded(x, places, bound)
  round_half_even(x, places)
}

#' Format Rounded Hazard Concentrations and Proportions
#'
#' Rounds values in the same way as [ssd_round()] and returns them as strings
#' that retain their significant trailing zeros, so that for example a value
#' of 0.302 with a standard error (SE) of 0.05 is returned as `"0.30"`.
#'
#' The strings are for reporting, in a table for example.
#' The values can be unrounded or already rounded, as rounding a rounded value
#' does not change it.
#' Values whose SE is missing, zero, or not finite are not rounded and a
#' warning is given.
#' Calculations should be performed on the unrounded values.
#'
#' @inheritParams ssd_round
#' @return A character vector of the rounded values.
#' @seealso [ssd_round()] and [ssd_hc()]
#' @export
#' @examples
#' ssd_format(0.302, se = 0.05)
#' ssd_format(5.6738, se = 0.4536)
#' ssd_format(1713, se = 1200)
#'
#' # a rounded value
#' ssd_format(ssd_round(0.302, se = 0.05), se = 0.05)
#'
#' # a hazard proportion close to 1
#' ssd_format(0.99952, se = 0.001, bound = 1)
#'
#' # to the second significant figure of the SE
#' ssd_format(25.1268, se = 7.6404, digits = 2)
#' ssd_format(2.5996, se = 0.2346, digits = 2)
#' ssd_format(2.5996, se = 0.2346, digits = "auto")
ssd_format <- function(x, se, bound = Inf, digits = 1) {
  rounded <- ssd_round(x, se, bound, digits)
  # digits from the rounded value so that 0.096 with an SE of 0.5,
  # which rounds to 0.1, is "0.1" not "0.10"
  places <- round_digits(rounded, rep_len(se, length(x)), bound, digits)
  formatted <- as.character(rounded)
  ok <- !is.na(places)
  formatted[ok] <- sprintf("%.*f", pmax(places[ok], 0), rounded[ok])
  formatted
}

chk_round <- function(round, ci) {
  chk_flag(ci)
  chk_flag(round)
  if (round && !ci) {
    abort_chk(
      "`round` must be FALSE when `ci` is FALSE ",
      "because the rounding is based on the standard error."
    )
  }
}

# For hazard proportions significant figures are counted from the distance
# to the nearest bound so that 0.99987 is not rounded to 1.00.
round_hcp <- function(x, bound = Inf) {
  digits <- round_digits(x$est, x$se, bound)
  warn_unrounded(x$est, digits, bound)
  # An estimate on a bound is exact but its limits are rounded from the SE.
  se_digits <- -first_place(round_half_even(x$se, one_signif_digits(x$se)))
  on_bound <- bound_distance(x$est, bound) == 0 & is.finite(x$se) & x$se > 0
  limit_digits <- digits
  limit_digits[on_bound %in% TRUE] <- se_digits[on_bound %in% TRUE]
  for (cl in c("lcl", "ucl")) {
    cl_digits <- pmax(
      limit_digits,
      one_signif_digits(x[[cl]], bound),
      na.rm = TRUE
    )
    cl_digits[is.na(limit_digits)] <- NA
    x[[cl]] <- round_half_even(x[[cl]], cl_digits)
  }
  x$se <- round_half_even(x$se, one_signif_digits(x$se))
  x$est <- round_half_even(x$est, digits)
  x
}

warn_unrounded <- function(x, digits, bound = Inf) {
  dist <- bound_distance(x, bound)
  n <- sum(is.finite(dist) & dist > 0 & is.na(digits))
  if (n) {
    wrn(
      n,
      " value",
      if (n > 1) "s were" else " was",
      " not rounded because the standard error is missing, zero, or not finite."
    )
  }
  invisible(n)
}

first_place <- function(x) {
  floor(log10(abs(x)))
}

bound_distance <- function(x, bound) {
  pmin(abs(x), bound - x)
}

one_signif_digits <- function(x, bound = Inf) {
  dist <- bound_distance(x, bound)
  digits <- rep(NA_real_, length(x))
  ok <- is.finite(dist) & dist > 0
  digits[ok] <- -first_place(dist[ok])
  digits
}

round_digits <- function(x, se, bound = Inf, digits = 1) {
  dist <- bound_distance(x, bound)
  ok <- is.finite(dist) & dist > 0 & is.finite(se) & se > 0
  if (identical(digits, "auto")) {
    digits <- auto_digits(se)
    se <- auto_se(se)
  } else {
    digits <- rep(digits, length(se))
  }
  se <- round_half_even(se, one_signif_digits(se) + digits - 1)
  places <- rep(NA_real_, length(x))
  places[ok] <- -first_place(pmin(se[ok], dist[ok])) + digits[ok] - 1
  places
}

chk_round_digits <- function(digits) {
  if (identical(digits, "auto")) {
    return(invisible(digits))
  }
  if (!vld_whole_number(digits) || digits < 1) {
    abort_chk("`digits` must be a positive whole number or \"auto\".")
  }
  invisible(digits)
}

# The three leading digits of the standard error, from 100 to 999.
leading_digits <- function(se) {
  ok <- is.finite(se) & se > 0
  lead <- rep(NA_real_, length(se))
  se <- signif(se[ok], 3)
  lead[ok] <- round(se / 10^first_place(se) * 100)
  lead
}

# The Particle Data Group rule: two significant figures of the standard
# error when its three leading digits are 100 to 354 and one when they are
# 355 to 949. From 950 to 999 it is rounded up to 1000 and two are kept.
auto_digits <- function(se) {
  lead <- leading_digits(se)
  digits <- rep(2, length(se))
  digits[lead %in% 355:949] <- 1
  digits
}

auto_se <- function(se) {
  up <- leading_digits(se) %in% 950:999
  se[up] <- 10^(first_place(signif(se[up], 3)) + 1)
  se
}

round_half_even <- function(x, digits) {
  ok <- !is.na(digits)
  x[ok] <- vapply(
    which(ok),
    function(i) round_half_even_digits(x[i], digits[i]),
    numeric(1)
  )
  x
}

# signif() to 15 digits removes binary representation error so that
# the half-even rule applies to the decimal value (e.g. 0.15 to 0.2).
round_half_even_digits <- function(x, digits) {
  if (digits >= 0) {
    return(round(signif(x * 10^digits, 15)) / 10^digits)
  }
  round(signif(x / 10^-digits, 15)) * 10^-digits
}
