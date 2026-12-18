# Copyright 2025 Australian Government Department of Climate Change,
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

test_that("[ works", {
  fit <- ssd_fit_dists(ssddata::ccme_boron)
  x <- fit[names(fit)]
  expect_identical(x, fit)
  x2 <- fit[2:3]
  expect_s3_class(x2, "fitdists")
  expect_snapshot(x2)
  x1 <- fit[4]
  expect_s3_class(x1, "fitdists")
  expect_snapshot(x1)
  x0 <- fit[FALSE]
  expect_s3_class(x1, "fitdists")
  expect_snapshot(x0)
})

test_that("[[]] works", {
  fit <- ssd_fit_dists(ssddata::ccme_boron)
  expect_error(fit[[names(fit)]])
  expect_error(fit[[2:3]], "inherits\\(x, \"tmbfit\"\\) is not TRUE")
  x1 <- fit[[4]]
  expect_s3_class(x1, "tmbfit")
  expect_snapshot(x1)
  lnorm <- fit[["lnorm"]]
  expect_identical(x1, lnorm)
  expect_error(fit[[FALSE]])
})

test_that("$ works", {
  fit <- ssd_fit_dists(ssddata::ccme_boron)
  lnorm <- fit$lnorm
  expect_s3_class(lnorm, "tmbfit")
  expect_snapshot(lnorm)
})
