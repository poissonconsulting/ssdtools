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

#' Confidence Interval Methods for SSDs
#'
#' Returns a character vector of the available non-deprecated
#' methods for getting the model averaged confidence limits for two or more
#' distributions.
#'
#' @returns A character vector of the available methods.
#' @keywords internal
#' @export
#'
#' @examples
#' ssd_ci_methods()
ssd_ci_methods <- function() {
  sort(c(
    "MACL",
    "GMACL",
    "multi_fixed",
    "multi_free",
    "arithmetic_samples",
    "geometric_samples",
    "weighted_samples"
  ))
  ## TODO: add "MATA" method?
}
