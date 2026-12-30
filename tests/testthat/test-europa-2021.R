# This recipe was run on v2.0.0 with 300 unseeded bodies and gave 3.57 +- 0.63 wt. % maximal water.
# Melwani Daswani et al. (2021) published 3.5 +- 0.6.
#
# The limits below are four standard errors of the difference between two 300-body runs, fixed before this test was first run:
#   mean:               4*0.63*sqrt(2/300) = 0.21
#   standard deviation: 4*0.63*sqrt(2/600) = 0.15
recipe_2021 <- run_accretr(recipe = "Europa2021", bootstrap_n = 300, cores = 2, seed = 2021)

test_that("the 2021 Europa recipe gives the published maximal water", {
  expect_lt(abs(recipe_2021[["Mean maximum H2O wt. %"]] - 3.57), 0.21)
  expect_lt(abs(recipe_2021[["Standard deviation maximum H2O wt. %"]] - 0.63), 0.15)
})

test_that("the 2021 Europa recipe keeps the compositions and result it had before the defaults changed", {
  materials <- lapply(AccretR_recipes$Europa2021$material_list, `[[`, 2)
  expect_identical(lapply(materials, head, 15), lapply(europa_2021_recipe()$material_list, `[[`, 2))
  expect_true(all(is.na(recipe_2021[paste("Mean", c("Ni", "Cr", "Mn", "P"), "wt. %")])))
  expect_equal(round(recipe_2021[["Mean maximum H2O wt. %"]], 2), 3.55)
  expect_equal(round(recipe_2021[["Standard deviation maximum H2O wt. %"]], 2), 0.62)
})

test_that("the default compositions change the water of the 2021 mix as calculated by hand", {
  # The change of -0.796 is the hand calculation in notes/comet-67p-composition.md. The same seed accretes the same particles in both runs, so the change has a smaller spread than either mean.
  # The change differs between bodies because their fractions differ. The spread of the water, 0.62, is proportional to the spread of the materials around the mean. The same ratio for the change of each material gives a standard deviation of 0.25 per body. The limit is four standard errors, 4*0.25/sqrt(300) = 0.058.
  default_mix <- list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition), list("Comet", Comet_67P_ice_rich),
                      list("CO", CO_composition), list("CK", CK_composition), list("CR", CR_composition))
  # The comet lacks only Ni, so the warning has one line.
  expect_warning(result <- run_accretr(recipe = "Europa2021", material_list = default_mix, bootstrap_n = 300, cores = 2, seed = 2021), "too high:\nNi: no value for Comet \\([0-9.]+% of the mass on average\\)$")
  change <- result[["Mean maximum H2O wt. %"]] - recipe_2021[["Mean maximum H2O wt. %"]]
  expect_lt(abs(change + 0.796), 0.058)
})
