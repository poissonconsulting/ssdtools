# Copyright 2015-2023 Province of British Columbia
# Copyright 2021 Environment and Climate Change Canada
# Copyright 2023-2025 Australian Government Department of Climate Change,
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

any_missing <- function(...) {
  x <- unlist(list(...))
  any(is.na(x) & !is.nan(x))
}

is.waive <- function(x) inherits(x, "waiver")

empty <- function(df) {
  is.null(df) || nrow(df) == 0 || ncol(df) == 0 || is.waive(df)
}

ggname <- function(prefix, grob) {
  grob$name <- grobName(grob, prefix)
  grob
}

# Look up a function by name in the ssdtools namespace only. Dispatching by
# string through do.call(), get(), exists() or match.fun() searches the whole
# search path, so an attached package exporting a function of the same name
# (e.g. actuar::mlnorm) could satisfy or mask an ssdtools hook (#479).
# Returns NULL when `name` is not an ssdtools function.
ns_fun <- function(name) {
  get0(
    name,
    envir = asNamespace("ssdtools"),
    mode = "function",
    inherits = FALSE
  )
}

is_bounds <- function(dist) {
  !is.null(ns_fun(paste0("b", dist)))
}

odds <- function(x) {
  x / (1 - x)
}

inv_odds <- function(x) {
  x / (1 + x)
}

rescale <- function(x, rescale) {
  if (is.infinite(rescale)) {
    return(odds(x))
  }
  x / rescale
}

unscale <- function(x, rescale) {
  if (is.infinite(rescale)) {
    return(inv_odds(x))
  }
  x * rescale
}

strip_loglogit <- function(x) {
  sub("^log(it){0,1}_", "", x)
}

measured_range <- function(x) {
  x <- x[!is.na(x)]
  x <- x[is.finite(x)]
  x <- x[x > 0]
  if (!length(x)) {
    return(c(NA_real_, NA_real_))
  }
  range(x)
}

replace_missing <- function(x, y) {
  y <- y[!names(y) %in% names(x)]
  x <- c(x, y)
  x
}

bound_data <- function(data, bounds) {
  bounds <- replace_missing(bounds, c(left = 1, right = 1))
  range <- measured_range(c(data$left, data$right))

  lower <- range[1] / 10^bounds["left"]
  upper <- range[2] * 10^bounds["right"]

  data$left[is.na(data$left) | data$left == 0] <- lower
  data$right[is.na(data$right) | is.infinite(data$right)] <- upper
  data
}

process_data <- function(data, left, right, weight = NULL) {
  if (is.null(weight)) {
    weight <- "weight"
    data$weight <- rep(1, nrow(data))
  } else {
    data[[weight]] <- as.numeric(data[[weight]])
  }

  data <- rename_data(data, left, right, weight)

  data$left[is.na(data$left)] <- 0
  data$right[is.na(data$right)] <- Inf
  data
}

rename_data <- function(data, left, right, weight) {
  data$left <- data[[left]]
  data$right <- data[[right]]
  data$weight <- data[[weight]]
  if (left != "left") {
    data[[left]] <- NULL
  }
  if (right != "right") {
    data[[right]] <- NULL
  }
  if (weight != "weight") {
    data[[weight]] <- NULL
  }
  data
}

# heavily tied extremes suggest censored values entered as exact values
# which is invalid and can cause convergence failure or degenerate fits
warn_tied_extremes <- function(
  data,
  left,
  right,
  min_ties = 3L,
  min_prop_ties = 0.25
) {
  x <- data$left[data$left == data$right & is.finite(data$left)]
  n <- length(x)
  if (!n) {
    return(invisible(FALSE))
  }
  # censoring requires separate left and right columns
  if (left == right) {
    extremes <- list(
      minimum = list(
        value = min(x),
        censoring = "left",
        censor = paste0(
          "with `",
          left,
          "` set to 0 and the value in a separate right column"
        )
      ),
      maximum = list(
        value = max(x),
        censoring = "right",
        censor = paste0(
          "with `",
          left,
          "` keeping the value and Inf in a separate right column"
        )
      )
    )
    see <- " (see the `right` argument of `ssd_fit_dists()`)"
  } else {
    extremes <- list(
      minimum = list(
        value = min(x),
        censoring = "left",
        censor = paste0(
          "with `",
          left,
          "` set to 0 and the value in `",
          right,
          "`"
        )
      ),
      maximum = list(
        value = max(x),
        censoring = "right",
        censor = paste0("with `", right, "` set to Inf")
      )
    )
    see <- NULL
  }
  tied <- FALSE
  for (extreme in names(extremes)) {
    value <- extremes[[extreme]]$value
    ties <- sum(x == value)
    if (ties >= min_ties && ties / n >= min_prop_ties) {
      wrn(
        ties,
        " of the ",
        n,
        " uncensored values are tied at the ",
        extreme,
        " (",
        value,
        "). If these are ",
        extremes[[extreme]]$censoring,
        "-censored values they should be entered ",
        extremes[[extreme]]$censor,
        see,
        "."
      )
      tied <- TRUE
    }
  }
  invisible(tied)
}

is_at_boundary <- function(
  fit,
  data,
  min_pmix = 0.5,
  range_shape1 = c(0.05, 20),
  range_shape2 = c(0.05, 20),
  regex = ".*"
) {
  dist <- .dist_tmbfit(fit)
  if (!is_bounds(dist)) {
    return(FALSE)
  }
  bounds <- bdist(dist, data, min_pmix, range_shape1, range_shape2)
  pars <- .pars_tmbfit(fit)
  pars <- pars[grepl(regex, names(pars))]

  lower <- as.numeric(bounds$lower[names(pars)])
  upper <- as.numeric(bounds$upper[names(pars)])

  pars_at_bounds(unlist(pars), lower, upper)
}

# A parameter clamped to a bound by the optimizer can differ from it by
# floating-point error.
pars_at_bounds <- function(pars, lower, upper) {
  tol <- sqrt(.Machine$double.eps)
  at_bound <- function(bound) {
    is.finite(bound) & abs(pars - bound) <= tol * pmax(1, abs(bound))
  }
  any(at_bound(lower) | at_bound(upper))
}

# the likelihood is unbounded as a log-scale scale parameter tends to zero
# on tied values so a negligible scale indicates a collapsed not a fitted model
is_degenerate <- function(fit, data, min_rel_scale = 1e-03) {
  x <- mean_weighted_values(data, weight = FALSE)
  x <- x[is.finite(x) & x > 0]
  sd_log <- stats::sd(log(x))
  if (length(x) < 2 || !is.finite(sd_log) || sd_log == 0) {
    return(FALSE)
  }
  ests <- unlist(estimates(fit))
  scales <- ests[grepl("^(sdlog|scalelog)\\d*$", names(ests))]
  any(scales < min_rel_scale * sd_log)
}

geomid <- function(x) {
  x <- x[is.finite(x)]
  x <- x[x > 0]
  if (!length(x)) {
    return(1)
  }
  exp(mean(log(range(x))))
}

adjust_data <- function(data, rescale, reweight, odds_max, silent) {
  censoring <- censoring(data)

  if (reweight) {
    data$weight <- data$weight / max(data$weight)
  }
  weighted <- max(data$weight)
  unequal <- any(data$weight != data$weight[1])

  if (rescale == "geomean") {
    rescale <- c(data$left, data$right)
    rescale <- geomid(rescale)
    data$left <- data$left / rescale
    data$right <- data$right / rescale
  } else if (rescale == "no") {
    rescale <- 1
  } else {
    data$left <- pmin(data$left, odds_max)
    data$left <- odds(data$left)
    data$right[is.infinite(data$right)] <- 1
    data$right <- odds(data$right)
    rescale <- Inf
  }

  list(
    data = data,
    censoring = censoring,
    rescale = rescale,
    weighted = weighted,
    unequal = unequal
  )
}

mean_weighted_values <- function(data, weight = TRUE) {
  x <- rowMeans(as.matrix(data[c("left", "right")]), na.rm = TRUE)
  if (!weight) {
    return(x)
  }
  w <- data$weight
  x <- x[w > 0]
  w <- w[w > 0]
  w <- round(w / min(w))
  rep(x, w)
}
