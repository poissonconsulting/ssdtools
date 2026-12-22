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
test_that("ssd_coef rounds by default", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  coef <- ssd_coef(fits)
  expect_s3_class(coef, "tbl")
  expect_identical(names(coef), c("dist", "term", "est", "se"))
  expect_identical(coef, tidy(fits, round = TRUE))
  expect_identical(coef, coef(fits, round = TRUE))
  expect_identical(coef[c("dist", "term")], tidy(fits)[c("dist", "term")])
  expect_snapshot_data(coef, "ssd_coef")
})

test_that("ssd_coef round = FALSE matches tidy", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  expect_identical(ssd_coef(fits, round = FALSE), tidy(fits))
  expect_identical(tidy(fits, round = FALSE), tidy(fits))
  expect_identical(coef(fits, round = FALSE), coef(fits))
})

test_that("ssd_coef rounds to second significant figure of se", {
  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")

  expect_identical(ssd_coef(fits)$est, c(2.56, 1.24))
  expect_identical(ssd_coef(fits)$se, c(0.23, 0.17))
})

test_that("ssd_coef rounded estimates are close to unrounded", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  rounded <- ssd_coef(fits)
  unrounded <- tidy(fits)
  expect_true(all(abs(rounded$est - unrounded$est) <= unrounded$se / 10))
  expect_equal(rounded$se, unrounded$se, tolerance = 0.05)
})

test_that("round_coef", {
  x <- tibble::tibble(
    dist = "a",
    term = c("scale", "pmix", "pmix", "meanlog", "scale", "shape", "scale"),
    est = c(73.012276, 0.99954321, 0.2552, -2.5616, 123456, 0.0996, 0),
    se = c(NaN, NA, 0.1444, 0.2346, 7640, 0.0996, NA)
  )
  x <- round_coef(x)
  expect_identical(x$est, c(73, 0.999543, 0.26, -2.56, 123500, 0.1, 0))
  expect_identical(x$se, c(NaN, NA, 0.14, 0.23, 7600, 0.1, NA))
})

test_that("ssd_coef errors", {
  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")

  expect_chk_error(ssd_coef(fits, round = NA))
  expect_chk_error(tidy(fits, round = 1))
  expect_chk_error(coef(fits, round = "yes"))
  expect_chk_error(ssd_coef(fits, TRUE))
})
