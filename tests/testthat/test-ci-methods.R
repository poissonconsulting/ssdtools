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

test_that("ssd_ci_methods", {
  expect_snapshot_value(ssd_ci_methods(), style = "deparse")
})

test_that("GMACL takes the weighted geometric mean of the confidence limits", {
  fits <- ssd_fit_dists(ssddata::ccme_boron, dists = c("lnorm", "gamma"))

  withr::local_seed(10)
  hc <- ssd_hc(
    fits,
    ci = TRUE,
    nboot = 10,
    ci_method = "GMACL",
    est_method = "geometric"
  )
  withr::local_seed(10)
  ind <- ssd_hc(fits, ci = TRUE, nboot = 10, average = FALSE)

  geomean <- function(x) exp(weighted.mean(log(x), ind$wt))
  expect_equal(hc$est, geomean(ind$est))
  expect_equal(hc$lcl, geomean(ind$lcl))
  expect_equal(hc$ucl, geomean(ind$ucl))
  expect_gt(hc$se, 0)
  expect_identical(hc$ci_method, "GMACL")
})
