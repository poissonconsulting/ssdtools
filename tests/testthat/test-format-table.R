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
test_that("ssd_format_table formats hazard concentrations with trailing zeros", {
  hc <- tibble::tibble(
    dist = "average",
    proportion = c(0.01, 0.05, 0.2),
    est = c(0.2672578, 1.2567784, 4.8100327),
    se = c(0.3730034, 0.8256536, 1.9893116),
    lcl = c(0.06769428, 0.5298157, 2.72613053),
    ucl = c(1.584046, 3.948769, 10.606897)
  )
  formatted <- ssd_format_table(hc)
  expect_s3_class(formatted, "tbl_df")
  expect_identical(names(formatted), names(hc))
  expect_identical(formatted$est, c("0.3", "1.3", "5"))
  expect_identical(formatted$se, c("0.4", "0.8", "2"))
  expect_identical(formatted$lcl, c("0.07", "0.5", "3"))
  expect_identical(formatted$ucl, c("1.6", "3.9", "11"))
  expect_identical(formatted$proportion, hc$proportion)
  expect_identical(formatted$dist, hc$dist)
})

test_that("ssd_format_table retains zeros that the numbers lose", {
  hc <- tibble::tibble(
    proportion = 0.05,
    est = 0.302,
    se = 0.052,
    lcl = 0.2,
    ucl = 0.4004
  )
  formatted <- ssd_format_table(hc)
  expect_identical(formatted$est, "0.30")
  expect_identical(formatted$se, "0.05")
  expect_identical(formatted$lcl, "0.20")
  expect_identical(formatted$ucl, "0.40")
})

test_that("ssd_format_table matches ssd_hc round", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  withr::with_seed(99, {
    hc <- ssd_hc(fits, proportion = c(0.01, 0.05, 0.2), ci = TRUE, nboot = 100)
  })
  withr::with_seed(99, {
    rounded <- ssd_hc(
      fits,
      proportion = c(0.01, 0.05, 0.2),
      ci = TRUE,
      nboot = 100,
      round = TRUE
    )
  })
  formatted <- ssd_format_table(hc)
  for (col in c("est", "se", "lcl", "ucl")) {
    expect_identical(as.numeric(formatted[[col]]), rounded[[col]])
  }
  expect_identical(ssd_format_table(rounded), formatted)
})

test_that("ssd_format_table matches ssd_hp round", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  withr::with_seed(99, {
    hp <- ssd_hp(
      fits,
      conc = c(1, 100, 1000),
      ci = TRUE,
      nboot = 100,
      proportion = TRUE
    )
  })
  withr::with_seed(99, {
    rounded <- ssd_hp(
      fits,
      conc = c(1, 100, 1000),
      ci = TRUE,
      nboot = 100,
      proportion = TRUE,
      round = TRUE
    )
  })
  formatted <- ssd_format_table(hp)
  for (col in c("est", "se", "lcl", "ucl")) {
    expect_identical(as.numeric(formatted[[col]]), rounded[[col]])
  }
  expect_identical(ssd_format_table(rounded), formatted)
  expect_identical(ssd_format_table(hp, bound = 1), formatted)
})

test_that("ssd_format_table bound for percentages", {
  hp <- tibble::tibble(
    conc = 1000,
    est = 99.952,
    se = 0.1,
    lcl = 99.52,
    ucl = 99.9991
  )
  expect_chk_error(ssd_format_table(hp), "must not be greater than `bound`")
  formatted <- ssd_format_table(hp, bound = 100)
  expect_identical(formatted$est, "99.95")
  expect_identical(formatted$ucl, "99.9991")
})

test_that("ssd_format_table matches rounded values for random tables", {
  withr::local_seed(42)
  n <- 2000
  se <- 10^runif(n, -3, 2)
  est <- se * 10^runif(n, -1, 2)
  hc <- tibble::tibble(
    proportion = 0.05,
    est = est,
    se = se,
    lcl = pmax(est - 2 * se, est / 50),
    ucl = est + 2 * se
  )
  rounded <- round_hcp(hc)
  formatted <- ssd_format_table(hc)
  for (col in c("est", "se", "lcl", "ucl")) {
    expect_identical(as.numeric(formatted[[col]]), rounded[[col]])
  }
  expect_identical(ssd_format_table(rounded), formatted)
  expect_identical(round_hcp(rounded), rounded)
})

test_that("round_hcp limits take the decimal place of the rounded estimate", {
  hc <- tibble::tibble(
    est = 0.95641,
    se = 3.78295,
    lcl = 0.0191283,
    ucl = 8.52231
  )
  rounded <- round_hcp(hc)
  expect_identical(rounded$est, 1)
  expect_identical(rounded$ucl, 9)
  expect_identical(rounded$lcl, 0.02)
  expect_identical(round_hcp(rounded), rounded)
  formatted <- ssd_format_table(hc)
  expect_identical(formatted$est, "1")
  expect_identical(formatted$ucl, "9")
  expect_identical(formatted$lcl, "0.02")
})

test_that("ssd_format_table warns and leaves values without standard errors", {
  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  hc <- ssd_hc(fits)
  expect_warning(
    formatted <- ssd_format_table(hc),
    "1 value was not rounded"
  )
  expect_identical(formatted$est, as.character(hc$est))
  expect_identical(formatted$se, NA_character_)
  expect_identical(formatted$lcl, NA_character_)
})

test_that("ssd_format_table formats coefficients", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  formatted <- ssd_format_table(tidy(fits))
  expect_identical(ssd_format_table(ssd_coef(fits)), formatted)
  expect_identical(ssd_format_table(coef(fits)), formatted)
  expect_identical(as.numeric(formatted$est), ssd_coef(fits)$est)
  expect_identical(as.numeric(formatted$se), ssd_coef(fits)$se)
  expect_identical(formatted$est[1:2], c("25.1", "0.95"))
  expect_identical(formatted$se[1:2], c("7.6", "0.22"))
  expect_snapshot_data(formatted, "coef_format")
})

test_that("ssd_format_table coefficients keep trailing zeros and handle missing se", {
  coef <- tibble::tibble(
    dist = "a",
    term = c("scale", "pmix", "meanlog", "shape", "scale"),
    est = c(73.012276, 0.99954321, 2.5996, 0.0996, 25.1268),
    se = c(NaN, NA, 0.2346, 0.0996, 7.04)
  )
  formatted <- ssd_format_table(coef)
  expect_identical(formatted$est, c("73.0", "0.999543", "2.60", "0.10", "25.1"))
  expect_identical(formatted$se, c("NaN", NA, "0.23", "0.10", "7.0"))
})

test_that("ssd_format_table errors", {
  hc <- tibble::tibble(proportion = 0.05, est = 1, se = 1, lcl = 1, ucl = 1)
  expect_chk_error(ssd_format_table(1))
  expect_chk_error(ssd_format_table(hc["est"]), "must have columns")
  expect_chk_error(ssd_format_table(hc, bound = 0))
  expect_chk_error(ssd_format_table(hc, bound = c(1, 2)))
  expect_chk_error(ssd_format_table(hc, 1))
})
