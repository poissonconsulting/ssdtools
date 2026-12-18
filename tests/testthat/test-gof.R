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

test_that("gof paper also", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  gof_statistic <- ssd_gof(fits, wt = TRUE)
  expect_snapshot_data(gof_statistic, "gof_statistic")

  lifecycle::expect_deprecated(
    gof <- ssd_gof(fits, pvalue = TRUE, wt = TRUE)
  )
  expect_snapshot_data(gof, "gof")
})

test_that("gof wt deprecated", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  expect_deprecated(
    gof_statistic <- ssd_gof(fits)
  )
  expect_snapshot_data(gof_statistic, "gof_statisticdep")
})

test_that("gof wt = FALSE still deprecated message", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  expect_deprecated(
    gof_statistic <- ssd_gof(fits, wt = FALSE)
  )
  expect_snapshot_data(gof_statistic, "gof_statisticwtFALSE")
})

test_that("gof censored same parameters2", {
  data <- ssddata::ccme_boron
  data$right <- data$Conc
  data$Conc[c(3, 6, 8)] <- NA

  fits <- ssd_fit_dists(data, right = "right", dists = c("llogis", "lnorm"))

  gof_statistic <- ssd_gof(fits, wt = TRUE)
  expect_snapshot_data(gof_statistic, "gof_statistic2")

  lifecycle::expect_deprecated(
    gof <- ssd_gof(fits, pvalue = TRUE, wt = TRUE)
  )
  expect_snapshot_data(gof, "gof2")
})

test_that("gof censored same parameters5", {
  data <- ssddata::ccme_boron
  data$right <- data$Conc
  data$Conc[c(3, 6, 8)] <- NA

  fits <- ssd_fit_dists(
    data,
    right = "right",
    dists = c("llogis_llogis", "lnorm_lnorm")
  )

  gof_statistic <- ssd_gof(fits, wt = TRUE)
  expect_snapshot_data(gof_statistic, "gof_statistic5")

  lifecycle::expect_deprecated(
    gof <- ssd_gof(fits, pvalue = TRUE, wt = TRUE)
  )
  expect_snapshot_data(gof, "gof5")
})

test_that("gof censored same diff parameters", {
  data <- ssddata::ccme_boron
  data$right <- data$Conc
  data$Conc[c(3, 6, 8)] <- NA

  fits <- ssd_fit_dists(
    data,
    right = "right",
    dists = c("llogis", "lnorm_lnorm")
  )

  gof_statistic <- ssd_gof(fits, wt = TRUE)
  expect_snapshot_data(gof_statistic, "gof_statisticn")

  lifecycle::expect_deprecated(
    gof <- ssd_gof(fits, pvalue = TRUE, wt = TRUE)
  )
  expect_snapshot_data(gof, "gofn")
})

test_that("gof fits2.3", {
  fits <- ssdtools:::fits2.3
  gof <- ssd_gof(fits, wt = TRUE)
  expect_snapshot_data(gof, "gof23")
})

test_that("gof statistics missing with fewer than 8 observations", {
  dists <- c("lnorm", "gamma")
  fits7 <- ssd_fit_dists(ssddata::ccme_boron[1:7, ], dists = dists)
  gof7 <- ssd_gof(fits7, wt = TRUE)
  expect_identical(gof7$ad, c(NA_real_, NA_real_))
  expect_identical(gof7$ks, c(NA_real_, NA_real_))
  expect_identical(gof7$cvm, c(NA_real_, NA_real_))
  expect_false(anyNA(gof7$aicc))

  fits8 <- ssd_fit_dists(ssddata::ccme_boron[1:8, ], dists = dists)
  gof8 <- ssd_gof(fits8, wt = TRUE)
  expect_false(anyNA(gof8[c("ad", "ks", "cvm")]))
  expect_identical(names(gof7), names(gof8))
})

test_that("gof rounds by default", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  gof <- ssd_gof(fits, wt = TRUE)
  raw <- ssd_gof(fits, wt = TRUE, round = FALSE)

  expect_identical(names(gof), names(raw))
  for (col in c("log_lik", "aic", "aicc", "bic", "delta")) {
    expect_identical(gof[[col]], round(raw[[col]], 1))
  }
  expect_identical(gof$wt, round(raw$wt, 3))
  for (col in c("ad", "ks", "cvm")) {
    expect_identical(gof[[col]], signif(raw[[col]], 3))
  }
  expect_identical(
    gof[c("dist", "npars", "nobs")],
    raw[c("dist", "npars", "nobs")]
  )
  expect_identical(ssd_gof(fits, wt = TRUE, round = TRUE), gof)
})

test_that("gof round = FALSE rounds nothing", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  raw <- ssd_gof(fits, wt = TRUE, round = FALSE)
  glance <- glance(fits, wt = TRUE)

  expect_identical(raw$delta, glance$delta)
  expect_identical(raw$wt, glance$wt)
  expect_identical(raw$aicc, glance$aicc)
  expect_false(isTRUE(all.equal(raw$wt, round(raw$wt, 3), tolerance = 1e-10)))
  expect_snapshot_data(raw, "gof_unrounded")

  withr::local_options(lifecycle_verbosity = "quiet")
  raw <- ssd_gof(fits, pvalue = TRUE, wt = TRUE, round = FALSE)
  expect_snapshot_data(raw, "gof_unrounded_pvalue")
})

test_that("gof rounds p-values to 2 significant figures", {
  withr::local_options(lifecycle_verbosity = "quiet")
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  gof <- ssd_gof(fits, pvalue = TRUE, wt = TRUE)
  raw <- ssd_gof(fits, pvalue = TRUE, wt = TRUE, round = FALSE)

  for (col in c("ad", "ks", "cvm")) {
    expect_identical(gof[[col]], signif(raw[[col]], 2))
  }
  expect_identical(gof$aicc, round(raw$aicc, 1))
})

test_that("gof rounds with missing statistics and the deprecated weight column", {
  fits <- ssd_fit_dists(ssddata::ccme_boron[1:7, ], dists = c("lnorm", "gamma"))
  gof <- ssd_gof(fits, wt = TRUE)
  expect_identical(gof$ad, c(NA_real_, NA_real_))
  expect_identical(gof$aicc, round(glance(fits, wt = TRUE)$aicc, 1))

  fits <- ssd_fit_dists(ssddata::ccme_boron)
  lifecycle::expect_deprecated(gof <- ssd_gof(fits, wt = FALSE))
  expect_identical(gof$weight, round(glance(fits, wt = TRUE)$wt, 3))
})

test_that("gof round must be a flag", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  expect_error(ssd_gof(fits, wt = TRUE, round = 1), "`round` must be a flag")
})

test_that("gof svalue returns the s-values of the tests", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  raw <- ssd_gof(fits, svalue = TRUE, wt = TRUE, round = FALSE)
  withr::local_options(lifecycle_verbosity = "quiet")
  pvalue <- ssd_gof(fits, pvalue = TRUE, wt = TRUE, round = FALSE)

  for (col in c("ad", "ks", "cvm")) {
    expect_equal(raw[[col]], -log2(pvalue[[col]]))
    expect_true(all(raw[[col]] >= 0))
  }
  others <- setdiff(names(raw), c("ad", "ks", "cvm"))
  expect_identical(raw[others], pvalue[others])
  expect_snapshot_data(raw, "gof_unrounded_svalue")
})

test_that("gof rounds s-values to 1 decimal place", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  gof <- ssd_gof(fits, svalue = TRUE, wt = TRUE)
  raw <- ssd_gof(fits, svalue = TRUE, wt = TRUE, round = FALSE)

  for (col in c("ad", "ks", "cvm")) {
    expect_identical(gof[[col]], round(raw[[col]], 1))
  }
  expect_snapshot_data(gof, "gof_svalue")
})

test_that("gof svalue missing with fewer than 8 observations", {
  fits <- ssd_fit_dists(ssddata::ccme_boron[1:7, ], dists = c("lnorm", "gamma"))
  gof <- ssd_gof(fits, svalue = TRUE, wt = TRUE)
  expect_identical(gof$ad, c(NA_real_, NA_real_))
})

test_that("gof pvalue = TRUE is deprecated", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  lifecycle::expect_deprecated(
    ssd_gof(fits, pvalue = TRUE, wt = TRUE),
    "svalue"
  )
  expect_no_condition(ssd_gof(fits, pvalue = FALSE, wt = TRUE))
})

test_that("gof svalue must be a flag and not combined with pvalue", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)
  expect_error(ssd_gof(fits, svalue = 1, wt = TRUE), "`svalue` must be a flag")
  expect_error(
    ssd_gof(fits, pvalue = TRUE, svalue = TRUE, wt = TRUE),
    "`pvalue` and `svalue` must not both be TRUE"
  )
})
