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

test_that("ssd_round reproduces ANZG worked examples", {
  expect_identical(
    ssd_round(
      c(5.6738, 1713, 0.335, 336.6, 938.6, 1503, 2525),
      se = c(0.4536, 1200, 3.53, 400, 500, 600, 800)
    ),
    c(5.7, 2000, 0.3, 300, 900, 1500, 2500)
  )
  expect_identical(
    ssd_round(c(7.450, 7.45, 7.550, 7.55, 7.4501, 7.5501), se = 0.1),
    c(7.4, 7.4, 7.6, 7.6, 7.5, 7.6)
  )
})

test_that("ssd_round rounds to first significant figure of se", {
  expect_identical(ssd_round(1.2649, se = 0.825), 1.3)
  expect_identical(ssd_round(1.2649, se = 0.0825), 1.26)
  expect_identical(ssd_round(12345, se = 210), 12300)
  expect_identical(
    ssd_round(c(1.2649, 12345), se = c(0.0825, 210)),
    c(1.26, 12300)
  )
})

test_that("ssd_round sets the decimal place from the rounded se", {
  expect_identical(ssd_round(0.0123, se = 0.00961), 0.01)
  expect_identical(ssd_round(0.0123, se = 0.00949), 0.012)
  expect_identical(ssd_round(1.2649, se = 0.96), 1)
})

test_that("ssd_round uses one significant figure when se greater than x", {
  expect_identical(ssd_round(1.2649, se = 2.1), 1)
  expect_identical(ssd_round(0.0372, se = 0.05), 0.04)
  expect_identical(ssd_round(1.2649, se = 1.2649), 1)
})

test_that("ssd_round warns and does not round when se missing", {
  expect_warning(
    expect_identical(ssd_round(1.2649, se = NA_real_), 1.2649),
    "^1 value was not rounded"
  )
  expect_warning(expect_identical(ssd_round(1.2649, se = 0), 1.2649))
  expect_warning(expect_identical(ssd_round(1.2649, se = Inf), 1.2649))
  expect_warning(
    expect_identical(
      ssd_round(c(1.2649, 1.2649, 1.2649), se = c(0.825, NA, NA)),
      c(1.3, 1.2649, 1.2649)
    ),
    "^2 values were not rounded"
  )
})

test_that("ssd_round errors when se negative", {
  expect_chk_error(
    ssd_round(1.2649, se = -0.825),
    "^`se` must"
  )
  expect_chk_error(ssd_round(c(1.2649, 1.2649), se = c(NA, -0.825)))
})

test_that("ssd_hc_bcanz checks ci before round", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  expect_chk_error(ssd_hc_bcanz(fit, ci = 1), "^`ci` must be a flag")
})

test_that("ssd_round rounds half to even on decimal value", {
  expect_identical(ssd_round(0.15, se = 0.1), 0.2)
  expect_identical(ssd_round(0.25, se = 0.1), 0.2)
  expect_identical(ssd_round(0.35, se = 0.1), 0.4)
  expect_identical(ssd_round(0.125, se = 0.01), 0.12)
  expect_identical(ssd_round(0.1251, se = 0.01), 0.13)
  expect_identical(ssd_round(25, se = 10), 20)
  expect_identical(ssd_round(35, se = 10), 40)
  expect_identical(ssd_round(2.5, se = 3), 2)
})

test_that("ssd_round handles special values", {
  expect_identical(ssd_round(numeric(), se = 1), numeric())
  expect_identical(ssd_round(NA_real_, se = 1), NA_real_)
  expect_identical(ssd_round(0, se = 1), 0)
  expect_identical(ssd_round(0, se = NA_real_), 0)
  expect_identical(ssd_round(Inf, se = 1), Inf)
  expect_identical(ssd_round(-1.2649, se = 0.0825), -1.26)
})

test_that("ssd_round errors on incompatible se", {
  expect_error(ssd_round(1), "argument \"se\" is missing")
  expect_error(ssd_round(1:3, se = 1:2), "`se` must be length 1")
  expect_chk_error(ssd_round("1", se = 1))
  expect_chk_error(ssd_round(1, se = "1"))
})

test_that("round_hcp rounds est, cls and se", {
  hc <- data.frame(
    dist = c("a", "b", "c"),
    est = c(1.2649, 1.2649, 0.0123),
    se = c(0.8254, 2.1, 0.00961),
    lcl = c(0.2987, 0.0372, 0.0000412),
    ucl = c(3.3812, 8.62, 12345.678),
    nboot = c(1000, 1000, 1000)
  )
  rounded <- round_hcp(hc)
  expect_identical(rounded$dist, hc$dist)
  expect_identical(rounded$nboot, hc$nboot)
  expect_identical(rounded$est, c(1.3, 1, 0.01))
  expect_identical(rounded$lcl, c(0.3, 0.04, 0.00004))
  expect_identical(rounded$ucl, c(3.4, 9, 12345.68))
  expect_identical(rounded$se, c(0.8, 2, 0.01))
})

test_that("round_hcp warns and does not round est without se", {
  hc <- data.frame(
    est = c(1.2649, 1.2649),
    se = c(0.8254, NA),
    lcl = c(0.2987, NA),
    ucl = c(3.3812, NA),
    nboot = c(1000, 1000)
  )
  expect_warning(rounded <- round_hcp(hc), "^1 value was not rounded")
  expect_identical(rounded$est, c(1.3, 1.2649))
  expect_identical(rounded$se, c(0.8, NA))
  expect_identical(rounded$lcl, c(0.3, NA))
})

test_that("round_hcp does not round cls when est not rounded", {
  hc <- data.frame(
    est = c(5.6738, 1.2649),
    se = c(0, 0.8254),
    lcl = c(5.6738, 0.2987),
    ucl = c(5.6738, 3.3812),
    nboot = c(1000, 1000)
  )
  expect_warning(rounded <- round_hcp(hc), "^1 value was not rounded")
  expect_identical(rounded$est, c(5.6738, 1.3))
  expect_identical(rounded$lcl, c(5.6738, 0.3))
  expect_identical(rounded$ucl, c(5.6738, 3.4))
})

test_that("ssd_hc round errors when ci is FALSE", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  expect_chk_error(
    ssd_hc(fit, round = TRUE),
    "`round` must be FALSE when `ci` is FALSE"
  )
  expect_chk_error(ssd_hc(fit, round = NA))
  expect_identical(ssd_hc(fit, round = FALSE), ssd_hc(fit))
})

test_that("ssd_hc round with ci", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  withr::with_seed(10, {
    hc <- ssd_hc(fit, proportion = c(0.05, 0.2), ci = TRUE, nboot = 100)
  })
  withr::with_seed(10, {
    rounded <- ssd_hc(
      fit,
      proportion = c(0.05, 0.2),
      ci = TRUE,
      nboot = 100,
      round = TRUE
    )
  })
  expect_identical(colnames(rounded), colnames(hc))
  expect_identical(rounded$est, ssd_round(hc$est, hc$se))
  expect_identical(rounded$se, signif(hc$se, 1))
})

test_that("ssd_hc_bcanz round defaults to ci", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  expect_identical(
    ssd_hc_bcanz(fit),
    ssd_hc_bcanz(fit, round = FALSE)
  )
  expect_chk_error(ssd_hc_bcanz(fit, round = TRUE))
  withr::with_seed(10, {
    hc <- ssd_hc_bcanz(fit, ci = TRUE, nboot = 100, round = FALSE)
  })
  withr::with_seed(10, {
    rounded <- ssd_hc_bcanz(fit, ci = TRUE, nboot = 100)
  })
  expect_identical(rounded$est, ssd_round(hc$est, hc$se))
})

test_that("round_hcp counts significant figures from nearest bound", {
  hp <- data.frame(
    est = c(0.0123, 0.9871, 0.00013, 0.99987, 0.0003, 0.99987),
    se = c(0.004, 0.004, 0.03, 0.03, 0.0005, 0.0005),
    lcl = c(0.00004, 0.97, 0, 0.9, 0.00001, 0.9981),
    ucl = c(0.0312, 0.99962, 0.1, 1, 0.0021, 0.99999),
    nboot = 1000
  )
  rounded <- round_hcp(hp, bound = 1)
  expect_identical(
    rounded$est,
    c(0.012, 0.987, 0.0001, 0.9999, 0.0003, 0.9999)
  )
  expect_identical(
    rounded$lcl,
    c(0.00004, 0.970, 0, 0.9, 0.00001, 0.9981)
  )
  expect_identical(
    rounded$ucl,
    c(0.031, 0.9996, 0.1, 1, 0.0021, 0.99999)
  )
  expect_identical(rounded$se, c(0.004, 0.004, 0.03, 0.03, 0.0005, 0.0005))
})

test_that("round_hcp rounds cls from the se when est is on a bound", {
  hp <- data.frame(
    est = c(1, 1, 0, 1),
    se = c(0.01, 0.01, 0.0096, NA),
    lcl = c(0.99312, 0.5234, 0, 0.99312),
    ucl = c(1, 1, 0.01234, 1),
    nboot = 1000
  )
  rounded <- round_hcp(hp, bound = 1)
  expect_identical(rounded$est, c(1, 1, 0, 1))
  expect_identical(rounded$lcl, c(0.993, 0.52, 0, 0.99312))
  expect_identical(rounded$ucl, c(1, 1, 0.01, 1))
})

test_that("round_hcp gives same digits on percent scale", {
  hp <- data.frame(
    est = c(0.0123, 0.99987),
    se = c(0.004, 0.0005),
    lcl = c(0.00004, 0.9981),
    ucl = c(0.0312, 0.99999),
    nboot = 1000
  )
  percent <- hp
  cols <- c("est", "se", "lcl", "ucl")
  percent[cols] <- percent[cols] * 100
  expect_equal(
    round_hcp(percent, bound = 100)[cols],
    round_hcp(hp, bound = 1)[cols] * 100
  )
})

test_that("ssd_hp round errors when ci is FALSE", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  expect_chk_error(
    ssd_hp(fit, conc = 1, proportion = TRUE, round = TRUE),
    "`round` must be FALSE when `ci` is FALSE"
  )
  expect_chk_error(ssd_hp(fit, conc = 1, proportion = TRUE, round = NA))
})

test_that("ssd_hp round with ci", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  hp <- function(proportion, round) {
    withr::with_seed(10, {
      ssd_hp(
        fit,
        conc = c(1, 100),
        ci = TRUE,
        nboot = 100,
        proportion = proportion,
        round = round
      )
    })
  }
  unrounded <- hp(TRUE, FALSE)
  rounded <- hp(TRUE, TRUE)
  expect_identical(colnames(rounded), colnames(unrounded))
  expect_identical(rounded, round_hcp(unrounded, bound = 1))
  expect_identical(
    hp(FALSE, TRUE),
    round_hcp(hp(FALSE, FALSE), bound = 100)
  )
})

test_that("ssd_hp_bcanz round defaults to ci", {
  fit <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  expect_identical(
    ssd_hp_bcanz(fit, proportion = TRUE),
    ssd_hp_bcanz(fit, proportion = TRUE, round = FALSE)
  )
  expect_chk_error(ssd_hp_bcanz(fit, proportion = TRUE, round = TRUE))
})

test_that("ssd_format retains significant trailing zeros", {
  expect_identical(ssd_format(0.302, se = 0.05), "0.30")
  expect_identical(ssd_format(0.3, se = 0.05), "0.30")
  expect_identical(ssd_format(1.2, se = 0.004), "1.200")
  expect_identical(ssd_format(2.96, se = 0.2), "3.0")
  expect_identical(ssd_format(10.04, se = 0.3), "10.0")
})

test_that("ssd_format matches ssd_round", {
  x <- c(5.6738, 1713, 0.335, 336.6, 938.6, 1503, 2525)
  se <- c(0.4536, 1200, 3.53, 400, 500, 600, 800)
  expect_identical(
    ssd_format(x, se),
    c("5.7", "2000", "0.3", "300", "900", "1500", "2500")
  )
  expect_identical(as.numeric(ssd_format(x, se)), ssd_round(x, se))
  expect_identical(
    ssd_format(c(7.450, 7.55, 7.4501), se = 0.1),
    c("7.4", "7.6", "7.5")
  )
  expect_identical(ssd_format(123456789, se = 1000), "123457000")
})

test_that("ssd_format warns and does not round when se missing", {
  expect_warning(
    expect_identical(ssd_format(1.2649, se = NA_real_), "1.2649"),
    "^1 value was not rounded"
  )
  expect_warning(
    expect_identical(
      ssd_format(c(1.2649, 1.2649), se = c(0.825, NA)),
      c("1.3", "1.2649")
    ),
    "^1 value was not rounded"
  )
})

test_that("ssd_format handles special values", {
  expect_identical(ssd_format(numeric(), se = 1), character())
  expect_identical(ssd_format(NA_real_, se = 1), NA_character_)
  expect_identical(ssd_format(0, se = 1), "0")
  expect_identical(ssd_format(Inf, se = 1), "Inf")
  expect_identical(ssd_format(-1.2649, se = 0.0825), "-1.26")
  expect_identical(ssd_format(-0.04, se = 0.5), "-0.04")
  expect_identical(ssd_format(0.04, se = 0.5), "0.04")
})

test_that("ssd_format errors on incompatible se", {
  expect_error(ssd_format(1), "argument \"se\" is missing")
  expect_error(ssd_format(1:3, se = 1:2), "`se` must be length 1")
  expect_chk_error(ssd_format("1", se = 1))
  expect_chk_error(ssd_format(1, se = -1))
})

test_that("ssd_format gives the same string for a rounded value", {
  x <- c(5.6738, 1713, 0.335, 0.302, 0.096)
  se <- c(0.4536, 1200, 3.53, 0.05, 0.5)
  expect_identical(ssd_format(ssd_round(x, se), se), ssd_format(x, se))
  expect_identical(ssd_format(0.3, se = 0.05), "0.30")
})

test_that("ssd_format gives one significant figure when rounding carries", {
  expect_identical(ssd_format(0.096, se = 0.5), "0.1")
  expect_identical(ssd_format(0.96, se = 5), "1")
  expect_identical(ssd_format(0.99904, se = 0.5, bound = 1), "0.999")
  expect_identical(ssd_format(0.996, se = 0.01), "1.00")
})

test_that("ssd_round and ssd_format count significant figures from bound", {
  expect_identical(ssd_round(0.9995, se = 0.001), 1)
  expect_identical(ssd_round(0.9995, se = 0.001, bound = 1), 0.9995)
  expect_identical(ssd_round(99.95, se = 0.1, bound = 100), 99.95)
  expect_identical(ssd_round(0.97255, se = 0.0285, bound = 1), 0.97)
  expect_identical(ssd_round(0.302, se = 0.05, bound = 1), 0.3)
  expect_identical(ssd_round(1, se = 0.1, bound = 1), 1)

  expect_identical(ssd_format(0.99952, se = 0.001, bound = 1), "0.9995")
  expect_identical(ssd_format(99.952, se = 0.1, bound = 100), "99.95")
  expect_identical(ssd_format(0.302, se = 0.05, bound = 1), "0.30")
  expect_identical(ssd_format(1, se = 0.1, bound = 1), "1")
})

test_that("ssd_round with bound matches ssd_hp round", {
  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = c("lnorm", "llogis"))
  conc <- c(0.1, 1, 10, 100, 1000)
  withr::local_seed(10)
  hp <- ssd_hp(fits, conc = conc, ci = TRUE, nboot = 10, proportion = TRUE)
  withr::local_seed(10)
  rounded <- ssd_hp(
    fits,
    conc = conc,
    ci = TRUE,
    nboot = 10,
    proportion = TRUE,
    round = TRUE
  )
  expect_identical(ssd_round(hp$est, hp$se, bound = 1), rounded$est)
  expect_identical(
    as.numeric(ssd_format(hp$est, hp$se, bound = 1)),
    rounded$est
  )
})

test_that("ssd_round and ssd_format error on invalid bound", {
  expect_chk_error(ssd_round(0.5, se = 0.1, bound = 0))
  expect_chk_error(ssd_round(0.5, se = 0.1, bound = c(1, 100)))
  expect_chk_error(ssd_round(0.5, se = 0.1, bound = NA_real_))
  expect_error(
    ssd_round(1.2, se = 0.1, bound = 1),
    "`x` must not be greater than `bound`"
  )
  expect_error(
    ssd_format(1.2, se = 0.1, bound = 1),
    "`x` must not be greater than `bound`"
  )
})

test_that("ssd_round and ssd_format digits default is one significant figure", {
  x <- c(5.6738, 1713, 0.302, 0.096, NA, 0)
  se <- c(0.4536, 1200, 0.05, 0.5, 1, 1)
  expect_identical(ssd_round(x, se, digits = 1), ssd_round(x, se))
  expect_identical(ssd_format(x, se, digits = 1), ssd_format(x, se))
})

test_that("ssd_round digits rounds to that significant figure of se", {
  expect_identical(ssd_round(5.6738, se = 0.4536, digits = 2), 5.67)
  expect_identical(ssd_round(5.6738, se = 0.4536, digits = 3), 5.674)
  expect_identical(ssd_round(25.1268, se = 7.6404, digits = 2), 25.1)
  expect_identical(ssd_round(123456, se = 7640, digits = 2), 123500)
  expect_identical(ssd_round(-2.5616, se = 0.2346, digits = 2), -2.56)
  # se of 0.0996 is 0.10 to two significant figures
  expect_identical(ssd_round(1.23456, se = 0.0996, digits = 2), 1.23)
  # se of 0.0996 is 0.1 to one significant figure
  expect_identical(ssd_round(1.23456, se = 0.0996), 1.2)
})

test_that("ssd_round digits gives that many significant figures when se greater", {
  expect_identical(ssd_round(1713, se = 12000, digits = 2), 1700)
  expect_identical(ssd_round(0.002604, se = 0.009973, digits = 2), 0.0026)
  expect_identical(
    ssd_round(0.99954, se = 0.01, bound = 1, digits = 2),
    0.99954
  )
  expect_identical(
    ssd_round(0.999543, se = 0.01, bound = 1, digits = 2),
    0.99954
  )
})

test_that("ssd_format digits retains significant trailing zeros", {
  expect_identical(ssd_format(25.1268, se = 7.6404, digits = 2), "25.1")
  expect_identical(ssd_format(2.5996, se = 0.2346, digits = 2), "2.60")
  expect_identical(ssd_format(73.012, se = 4.1, digits = 2), "73.0")
  expect_identical(ssd_format(123456, se = 7640, digits = 2), "123500")
  expect_identical(ssd_format(0.0996, se = 0.5, digits = 2), "0.10")
  x <- c(5.6738, 1713, 0.302, 0.096)
  se <- c(0.4536, 1200, 0.05, 0.5)
  expect_identical(
    as.numeric(ssd_format(x, se, digits = 2)),
    ssd_round(x, se, digits = 2)
  )
  expect_identical(
    ssd_format(ssd_round(x, se, digits = 2), se, digits = 2),
    ssd_format(x, se, digits = 2)
  )
})

test_that("ssd_round digits matches ssd_coef where se less than estimate", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  coef <- tidy(fits)
  expect_true(all(coef$se < abs(coef$est)))
  bound <- ifelse(coef$term == "pmix", 1, Inf)
  rounded <- mapply(ssd_round, coef$est, coef$se, bound, digits = 2)
  expect_identical(rounded, ssd_coef(fits)$est)
})

test_that("ssd_round and ssd_format error on invalid digits", {
  expect_chk_error(ssd_round(1, 1, digits = 0))
  expect_chk_error(ssd_round(1, 1, digits = 1.5))
  expect_chk_error(ssd_round(1, 1, digits = c(1, 2)))
  expect_chk_error(ssd_round(1, 1, digits = NA_real_))
  expect_chk_error(ssd_format(1, 1, digits = 0))
})

test_that("ssd_round digits auto uses two significant figures for small leading digits", {
  expect_identical(ssd_round(5.67384, se = 0.1, digits = "auto"), 5.67)
  expect_identical(ssd_round(5.67384, se = 0.354, digits = "auto"), 5.67)
  expect_identical(ssd_round(2.3816, se = 1.146, digits = "auto"), 2.4)
  expect_identical(ssd_round(4.81, se = 1.8156, digits = "auto"), 4.8)
  expect_identical(ssd_round(123456, se = 2400, digits = "auto"), 123500)
})

test_that("ssd_round digits auto uses one significant figure for large leading digits", {
  expect_identical(ssd_round(5.67384, se = 0.355, digits = "auto"), 5.7)
  expect_identical(ssd_round(5.67384, se = 0.4536, digits = "auto"), 5.7)
  expect_identical(ssd_round(5.67384, se = 0.949, digits = "auto"), 5.7)
  expect_identical(ssd_round(1.2568, se = 0.7824, digits = "auto"), 1.3)
  expect_identical(ssd_round(123456, se = 7640, digits = "auto"), 123000)
})

test_that("ssd_round digits auto rounds the se up from 950", {
  expect_identical(ssd_round(5.67384, se = 0.95, digits = "auto"), 5.7)
  expect_identical(ssd_round(5.67384, se = 0.999, digits = "auto"), 5.7)
  expect_identical(ssd_round(5.67384, se = 1, digits = "auto"), 5.7)
  # the published rule changes decimal place at this point
  expect_identical(ssd_round(5.67384, se = 0.949), 5.7)
  expect_identical(ssd_round(5.67384, se = 0.999), 6)
})

test_that("ssd_round digits auto classifies the se from three significant figures", {
  expect_identical(
    leading_digits(c(0.1, 0.3544, 0.3549, 0.9496, 12.34)),
    c(100, 354, 355, 950, 123)
  )
  expect_identical(leading_digits(c(NA, 0, Inf, -1)), rep(NA_real_, 4))
  expect_identical(
    auto_digits(c(0.1, 0.354, 0.355, 0.949, 0.95, 0.999)),
    c(2, 2, 1, 1, 2, 2)
  )
  expect_identical(auto_se(c(0.354, 0.95, 0.0999, 96)), c(0.354, 1, 0.1, 100))
})

test_that("ssd_round digits auto is between one and two significant figures", {
  x <- c(0.2673, 1.2568, 2.3816, 4.81)
  se <- c(0.4021, 0.7824, 1.146, 1.8156)
  auto <- ssd_round(x, se, digits = "auto")
  expect_identical(auto, c(0.3, 1.3, 2.4, 4.8))
  expect_true(all(
    auto == ssd_round(x, se, digits = 1) | auto == ssd_round(x, se, digits = 2)
  ))
})

test_that("ssd_round digits auto limits the change to a fraction of the se", {
  withr::local_seed(42)
  se <- 10^runif(1000, -3, 3)
  x <- se * runif(1000, 2, 100)
  expect_lt(max(abs(ssd_round(x, se, digits = "auto") - x) / se), 0.15)
  expect_gt(max(abs(ssd_round(x, se) - x) / se), 0.4)
})

test_that("ssd_round digits auto handles special values and bounds", {
  expect_warning(
    expect_identical(
      ssd_round(c(1.234, 1.234), c(NA, 0.3), digits = "auto"),
      c(1.234, 1.23)
    ),
    "1 value was not rounded"
  )
  expect_identical(ssd_round(0, 1, digits = "auto"), 0)
  expect_identical(
    ssd_round(0.99952, se = 0.2, bound = 1, digits = "auto"),
    0.99952
  )
  expect_identical(
    ssd_round(0.99952, se = 0.5, bound = 1, digits = "auto"),
    0.9995
  )
  expect_identical(ssd_round(-2.5616, se = 0.2346, digits = "auto"), -2.56)
})

test_that("ssd_format digits auto retains significant trailing zeros", {
  expect_identical(ssd_format(2.5996, se = 0.2346, digits = "auto"), "2.60")
  expect_identical(ssd_format(2.5996, se = 0.4346, digits = "auto"), "2.6")
  expect_identical(ssd_format(5.0012, se = 0.96, digits = "auto"), "5.0")
  x <- c(0.2673, 1.2568, 2.3816, 4.81)
  se <- c(0.4021, 0.7824, 1.146, 1.8156)
  expect_identical(
    as.numeric(ssd_format(x, se, digits = "auto")),
    ssd_round(x, se, digits = "auto")
  )
  expect_identical(
    ssd_format(ssd_round(x, se, digits = "auto"), se, digits = "auto"),
    ssd_format(x, se, digits = "auto")
  )
})

test_that("ssd_round and ssd_format error on invalid digits string", {
  expect_chk_error(ssd_round(1, 1, digits = "pdg"), "positive whole number or")
  expect_chk_error(ssd_round(1, 1, digits = c("auto", "auto")))
  expect_chk_error(ssd_format(1, 1, digits = NA_character_))
})
