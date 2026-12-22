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

test_that("ssd_dists_bcanz works", {
  expect_identical(
    ssd_dists_bcanz(),
    c(
      "gamma",
      "lgumbel",
      "llogis",
      "lnorm",
      "lnorm_lnorm",
      "weibull"
    )
  )
})

test_that("ssd_dists_bcanz works", {
  fit <- ssd_fit_bcanz(data = ssddata::ccme_boron)
  withr::with_seed(50, {
    hc <- ssd_hc_bcanz(fit)
    lifecycle::expect_deprecated(
      hp <- ssd_hp_bcanz(fit),
      "ssd_hp\\(proportion = FALSE\\) was deprecated"
    )
  })
  expect_snapshot_data(hc, "hc_chloride")
  expect_snapshot_data(hp, "hp_chloride")
})

test_that("ssd_dists_bcanz proportion = TRUE", {
  fit <- ssd_fit_bcanz(data = ssddata::ccme_boron)
  withr::with_seed(50, {
    hp <- ssd_hp_bcanz(fit, proportion = TRUE)
  })
  expect_snapshot_data(hp, "hp_chloride_proportion")
})

test_that("ssd_fit_bcanz drops lnorm_lnorm collapsed onto tied values", {
  # 26 of 78 values tied at the maximum; full precision required to reproduce
  data <- data.frame(
    Conc = c(
      882,
      882,
      314.152694603729,
      99.934369602017597,
      882,
      31.410745692261401,
      217.23125610933201,
      548.68470187722301,
      41.240569143720698,
      882,
      26.1934042762534,
      882,
      286.30579376186699,
      882,
      882,
      143.44931088188901,
      94.392197608371106,
      882,
      56.070642028172102,
      235.241033063988,
      882,
      273.66899429740198,
      7.5035334574408399,
      67.382640559928504,
      882,
      882,
      882,
      125.40087037586601,
      882,
      425.54118271294499,
      262.16736467427302,
      48.664968593418102,
      373.62520761574098,
      200.21792509352201,
      882,
      101.719906682825,
      882,
      87.289545820365305,
      415.03393363020302,
      882,
      217.90223182246601,
      882,
      2.1923546854067602,
      882,
      40.251820114145701,
      1.45440646634085,
      322.115289288285,
      882,
      43.719013886286596,
      882,
      32.775135005641097,
      882,
      457.80476903359499,
      159.462758794525,
      45.988450304559599,
      39.010971942049302,
      882,
      33.816123703167101,
      34.242819592093802,
      3.8805474452034701,
      37.929171644778599,
      146.89570409266099,
      56.532739819203897,
      34.8395083190237,
      261.30717414838398,
      882,
      235.34486470400699,
      124.019428939394,
      97.889697348463102,
      22.764786082144301,
      259.42516653573699,
      882,
      102.010527771756,
      882,
      1.75410407168703,
      378.01409319284602,
      882,
      130.50168925218799
    )
  )
  expect_warning(
    expect_warning(
      fit <- ssd_fit_bcanz(data),
      "Distribution 'lnorm_lnorm' failed to fit.*collapsed onto tied values"
    ),
    "tied at the maximum"
  )
  expect_identical(
    names(fit),
    c("gamma", "lgumbel", "llogis", "lnorm", "weibull")
  )

  expect_warning(
    fit_no_mix <- ssd_fit_bcanz(data, dists = ssd_dists_bcanz(npars = 2)),
    "tied at the maximum"
  )
  expect_equal(
    ssd_hc(fit, ci = FALSE)$est,
    ssd_hc(fit_no_mix, ci = FALSE)$est
  )
  expect_silent(ssd_fit_bcanz(data, silent = TRUE))
})

test_that("ssd_fit_bcanz retains lnorm_lnorm without ties", {
  fit <- ssd_fit_bcanz(ssddata::ccme_boron)
  expect_true("lnorm_lnorm" %in% names(fit))
})

test_that("ssd_hc_bcanz messages when adjacent estimates round to the same value", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  withr::local_seed(99)
  expect_message(
    hc <- ssd_hc_bcanz(
      fits,
      proportion = c(0.21, 0.05, 0.2),
      ci = TRUE,
      nboot = 10,
      min_pboot = 0
    ),
    "^The estimates for proportions 0\\.2 and 0\\.21 are equal after rounding\\.$"
  )
  expect_identical(hc$proportion, c(0.21, 0.05, 0.2))
  expect_identical(hc$est, c(5, 1.3, 5))

  withr::local_seed(99)
  unrounded <- expect_no_message(
    ssd_hc_bcanz(
      fits,
      proportion = c(0.21, 0.05, 0.2),
      ci = TRUE,
      nboot = 10,
      min_pboot = 0,
      round = FALSE
    )
  )
  expect_false(unrounded$est[1] == unrounded$est[3])
})

test_that("ssd_hc_bcanz does not message when no adjacent estimates are equal", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  withr::local_seed(99)
  expect_no_message(
    ssd_hc_bcanz(fits, ci = TRUE, nboot = 10, min_pboot = 0)
  )
  expect_no_message(ssd_hc_bcanz(fits))
})

test_that("msg_tied_hc names each pair of adjacent tied proportions", {
  hc <- data.frame(
    proportion = c(0.2, 0.01, 0.1, 0.05),
    est = c(5, 1, 5, 1)
  )
  expect_message(
    msg_tied_hc(hc),
    "^The estimates for proportions 0\\.01 and 0\\.05, and 0\\.1 and 0\\.2 are equal after rounding\\.$"
  )
  hc$est <- c(5, 1, NA, 1)
  expect_message(
    msg_tied_hc(hc),
    "^The estimates for proportions 0\\.01 and 0\\.05 are equal after rounding\\.$"
  )
  hc$est <- c(5, 1, 3, 2)
  expect_no_message(msg_tied_hc(hc))
  expect_no_message(msg_tied_hc(hc[1, ]))
  expect_no_message(msg_tied_hc(hc[0, ]))
})

test_that("ssd_fit_bcanz fits are identical to default ssd_fit_dists fits", {
  expect_identical(ssd_dists_bcanz(), eval(formals(ssd_fit_dists)$dists))

  expect_identical_fits <- function(bcanz, default) {
    expect_identical(estimates(bcanz), estimates(default))
    expect_identical(glance(bcanz, wt = TRUE), glance(default, wt = TRUE))
  }
  for (data in list(ssddata::ccme_boron, ssddata::ccme_cadmium)) {
    expect_identical_fits(ssd_fit_bcanz(data), ssd_fit_dists(data))
    expect_identical_fits(
      ssd_fit_bcanz(data, rescale = TRUE),
      ssd_fit_dists(data, rescale = TRUE)
    )
  }
})

test_that("ssd_hc_bcanz and ssd_hp_bcanz estimates are identical to ssd_hc and ssd_hp", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  expect_identical(
    ssd_hc_bcanz(fits, round = FALSE),
    ssd_hc(fits, proportion = c(0.01, 0.05, 0.1, 0.2))
  )
  expect_identical(
    ssd_hp_bcanz(fits, proportion = TRUE, round = FALSE),
    ssd_hp(fits, proportion = TRUE)
  )
})

test_that("ssd_hc_bcanz and ssd_hp_bcanz work with a single bootstrap sample", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  hc <- ssd_hc_bcanz(fits, nboot = 1)
  expect_identical(hc, ssd_hc_bcanz(fits))

  withr::local_seed(99)
  hc <- ssd_hc_bcanz(fits, ci = TRUE, nboot = 1, round = FALSE)
  expect_equal(hc$nboot, rep(1, 4))
  expect_identical(hc$est, ssd_hc_bcanz(fits, round = FALSE)$est)
  expect_identical(hc$se, rep(NA_real_, 4))
  expect_identical(hc$lcl, hc$ucl)
  expect_true(all(hc$lcl > 0))

  withr::local_seed(99)
  hp <- ssd_hp_bcanz(
    fits,
    ci = TRUE,
    nboot = 1,
    proportion = TRUE,
    round = FALSE
  )
  expect_equal(hp$nboot, 1)
  expect_identical(hp$se, NA_real_)
  expect_identical(hp$lcl, hp$ucl)
})

test_that("ssd_hc_bcanz rounds by default without confidence limits", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  hc <- ssd_hc_bcanz(fits)
  unrounded <- ssd_hc_bcanz(fits, round = FALSE)
  expect_identical(hc$est, c(0.3, 1.3, 2, 5))
  expect_identical(hc[names(hc) != "est"], unrounded[names(unrounded) != "est"])
  expect_identical(hc$se, rep(NA_real_, 4))
  expect_identical(hc$lcl, rep(NA_real_, 4))
  expect_identical(hc$ucl, rep(NA_real_, 4))
  expect_equal(hc$nboot, rep(0, 4))
  expect_identical(ssd_hc_bcanz(fits, round = TRUE), hc)
})

test_that("ssd_hc_bcanz rounding without confidence limits uses 100 bootstrap samples", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  withr::with_seed(222, {
    boot <- ssd_hc_bcanz(fits, ci = TRUE, nboot = 100, round = FALSE)
  })
  expect_identical(ssd_hc_bcanz(fits)$est, ssd_round(boot$est, boot$se))
})

test_that("ssd_hc_bcanz rounding without confidence limits is reproducible", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  withr::with_seed(1, hc1 <- ssd_hc_bcanz(fits))
  withr::with_seed(2, hc2 <- ssd_hc_bcanz(fits))
  expect_identical(hc1, hc2)
})

test_that("ssd_hc_bcanz rounding without confidence limits leaves the random number state", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  withr::local_seed(42)
  seed <- .Random.seed
  ssd_hc_bcanz(fits)
  expect_identical(.Random.seed, seed)
  ssd_hp_bcanz(fits, proportion = TRUE)
  expect_identical(.Random.seed, seed)
})

test_that("ssd_hc_bcanz rounds each distribution without confidence limits", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  hc <- ssd_hc_bcanz(fits, proportion = 0.05, average = FALSE)
  unrounded <- ssd_hc_bcanz(
    fits,
    proportion = 0.05,
    average = FALSE,
    round = FALSE
  )
  expect_identical(hc$dist, unrounded$dist)
  expect_false(identical(hc$est, unrounded$est))
  expect_equal(hc$est, unrounded$est, tolerance = 0.1)
})

test_that("ssd_hc_bcanz warns and does not round when no standard error", {
  data <- ssddata::ccme_boron
  data$Weight <- rep(c(1, 2), 14)
  fits <- ssd_fit_dists(data, weight = "Weight", dists = ssd_dists_bcanz())

  expect_warning(
    hc <- ssd_hc_bcanz(fits),
    "4 values were not rounded"
  )
  expect_identical(hc, ssd_hc_bcanz(fits, round = FALSE))
})

test_that("ssd_hp_bcanz rounds by default without confidence limits", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  hp <- ssd_hp_bcanz(fits, conc = c(1, 100), proportion = TRUE)
  unrounded <- ssd_hp_bcanz(
    fits,
    conc = c(1, 100),
    proportion = TRUE,
    round = FALSE
  )
  expect_identical(hp$est, c(0.04, 0.97))
  expect_identical(hp[names(hp) != "est"], unrounded[names(unrounded) != "est"])
  expect_identical(hp$se, rep(NA_real_, 2))

  withr::with_seed(222, {
    boot <- ssd_hp_bcanz(
      fits,
      conc = c(1, 100),
      ci = TRUE,
      nboot = 100,
      proportion = TRUE,
      round = FALSE
    )
  })
  expect_identical(hp$est, ssd_round(boot$est, boot$se, bound = 1))
})

test_that("ssd_hp_bcanz rounds percentages without confidence limits", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  lifecycle::expect_deprecated(
    hp <- ssd_hp_bcanz(fits, conc = c(1, 100), proportion = FALSE)
  )
  expect_identical(hp$est, c(4, 97))
})

test_that("ssd_hc_bcanz and ssd_hp_bcanz error on invalid ci or round", {
  fits <- ssd_fit_bcanz(ssddata::ccme_boron)

  expect_chk_error(ssd_hc_bcanz(fits, round = NA))
  expect_chk_error(ssd_hc_bcanz(fits, ci = 1))
  expect_chk_error(ssd_hp_bcanz(fits, proportion = TRUE, round = "yes"))
})
