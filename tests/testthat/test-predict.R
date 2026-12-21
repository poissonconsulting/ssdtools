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

test_that("predict", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  pred <- predict(
    fits,
    ci_method = "weighted_samples",
    est_method = "arithmetic"
  )
  expect_s3_class(pred, "tbl")
  expect_snapshot_data(pred, "pred_dists")
})

test_that("predict cis", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  withr::with_seed(50, {
    pred <- predict(
      fits,
      ci = TRUE,
      nboot = 10L,
      ci_method = "MACL",
      est_method = "arithmetic"
    )
  })
  expect_s3_class(pred, "tbl")
  expect_snapshot_data(pred, "pred_cis")
})

test_that("predict not average", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  expect_true(is.fitdists(fits))

  pred <- predict(fits, average = FALSE, ci_method = "weighted_samples")
  expect_s3_class(pred, "tbl")
  expect_snapshot_data(pred, "pred_notaverage")
})

test_that("predict cis fitburrlioz", {
  fits <- ssd_fit_burrlioz(ssddata::ccme_boron)

  expect_true(is.fitdists(fits))
  withr::with_seed(50, {
    pred <- predict(fits, ci = TRUE, nboot = 10L)
  })
  expect_s3_class(pred, "tbl")
  expect_snapshot_data(pred, "pred_cis_burrlioz")
})


test_that("predict passes samples through to ssd_hc", {
  fits <- ssd_fit_dists(ssddata::ccme_boron)

  withr::with_seed(50, {
    pred <- predict(fits, ci = TRUE, nboot = 10L, samples = TRUE)
  })
  withr::with_seed(50, {
    hc <- ssd_hc(
      fits,
      proportion = 1:99 / 100,
      ci = TRUE,
      nboot = 10L,
      samples = TRUE
    )
  })
  expect_true("samples" %in% names(pred))
  expect_true(any(lengths(pred$samples) > 0))
  expect_equal(pred$samples, hc$samples)
})

test_that("predict passes save_to through to ssd_hc", {
  dir <- withr::local_tempdir()

  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = "lnorm")
  withr::with_seed(102, {
    pred <- predict(
      fits,
      proportion = c(0.05, 0.5),
      nboot = 3,
      ci = TRUE,
      ci_method = "multi_fixed",
      save_to = dir
    )
  })
  expect_s3_class(pred, "tbl")
  expect_identical(
    list.files(dir),
    c(
      "data_000000000_lnorm.csv",
      "data_000000001_lnorm.csv",
      "data_000000002_lnorm.csv",
      "data_000000003_lnorm.csv",
      "estimates_000000000_lnorm.rds",
      "estimates_000000001_lnorm.rds",
      "estimates_000000002_lnorm.rds",
      "estimates_000000003_lnorm.rds"
    )
  )
})

test_that("predict matches ssd_hc with and without average", {
  data <- ssddata::ccme_glyphosate

  use_dists <- c(
    "lnorm",
    "llogis",
    "lgumbel",
    "weibull",
    "gamma",
    "lnorm_lnorm"
  )

  fit <- ssd_fit_dists(
    data = data,
    left = "Conc",
    dists = use_dists,
    silent = TRUE,
    reweight = FALSE,
    min_pmix = 0,
    computable = TRUE,
    at_boundary_ok = FALSE,
    rescale = FALSE
  )

  ave5 <- ssd_hc(fit, est_method = "arithmetic")
  multi5 <- ssd_hc(fit)

  expect_snapshot_data(ave5, "ave5")
  expect_snapshot_data(multi5, "multi5")

  pred_multi <- predict(fit, ci = FALSE)
  pred_ave <- predict(fit, ci = FALSE, est_method = "arithmetic")

  expect_identical(pred_ave[pred_ave$proportion == 0.05, ]$est, ave5$est)
  expect_identical(pred_multi[pred_ave$proportion == 0.05, ]$est, multi5$est)
})

test_that("predict passes round through to ssd_hc", {
  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = c("lnorm", "gamma"))
  proportion <- c(0.05, 0.5)

  withr::local_seed(10)
  pred <- predict(fits, proportion = proportion, ci = TRUE, nboot = 10)
  withr::local_seed(10)
  rounded <- predict(
    fits,
    proportion = proportion,
    ci = TRUE,
    nboot = 10,
    round = TRUE
  )
  withr::local_seed(10)
  hc <- ssd_hc(
    fits,
    proportion = proportion,
    ci = TRUE,
    nboot = 10,
    round = TRUE
  )

  expect_identical(rounded, hc)
  expect_identical(rounded$est, ssd_round(pred$est, pred$se))
  expect_false(identical(rounded$est, pred$est))
  expect_error(
    predict(fits, round = TRUE),
    "`round` must be FALSE when `ci` is FALSE"
  )
  expect_identical(
    names(formals(predict.fitdists))[-(1:2)],
    setdiff(names(formals(ssd_hc.fitdists))[-(1:2)], "multi_est")
  )
})

test_that("predict.fitburrlioz passes samples, save_to and round through to ssd_hc", {
  fits <- ssd_fit_burrlioz(ssddata::ccme_boron)
  proportion <- c(0.05, 0.2)
  dir <- withr::local_tempdir()

  withr::local_seed(10)
  pred <- predict(fits, proportion = proportion, ci = TRUE, nboot = 10)
  withr::local_seed(10)
  rounded <- predict(
    fits,
    proportion = proportion,
    ci = TRUE,
    nboot = 10,
    samples = TRUE,
    save_to = dir,
    round = TRUE
  )
  withr::local_seed(10)
  hc <- ssd_hc(
    fits,
    proportion = proportion,
    ci = TRUE,
    nboot = 10,
    parametric = TRUE,
    samples = TRUE,
    round = TRUE
  )

  expect_identical(rounded, hc)
  expect_true(all(lengths(rounded$samples) > 0))
  expect_gt(length(list.files(dir)), 0)
  expect_identical(rounded$est, ssd_round(pred$est, pred$se))
  expect_false(identical(rounded$est, pred$est))
  expect_error(
    predict(fits, round = TRUE),
    "`round` must be FALSE when `ci` is FALSE"
  )
  expect_identical(
    names(formals(predict.fitburrlioz))[-(1:2)],
    names(formals(ssd_hc.fitburrlioz))[-(1:2)]
  )
})
