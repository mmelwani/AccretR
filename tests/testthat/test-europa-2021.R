# The planning review ran this recipe on v2.0.0 with 300 unseeded bodies and got 3.57 +- 0.63 wt. % maximal water.
# Melwani Daswani et al. (2021) published 3.5 +- 0.6.
#
# The limits below are four standard errors of the difference between two 300-body runs, fixed before this test was first run:
#   mean:               4*0.63*sqrt(2/300) = 0.21
#   standard deviation: 4*0.63*sqrt(2/600) = 0.15
test_that("the 2021 Europa recipe gives the published maximal water", {
  result <- do.call(run_accretr, c(europa_2021_recipe(), list(bootstrap_n = 300, cores = 2, seed = 2021)))
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 3.57), 0.21)
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - 0.63), 0.15)
})
