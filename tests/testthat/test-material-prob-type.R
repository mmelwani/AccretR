# Expected values are the hand calculations in notes/number-or-mass-fractions.md. The standard deviation over bodies was 0.07 wt. % with 100 km particles in v2.0.0, so the limit for the mean of 20 bodies is four standard errors, 4*0.07/sqrt(20) = 0.063.
europa_water <- function(...) {
  recipe <- modifyList(europa_2021_recipe(), list(particle_radius_fn = embryos_100km))
  do.call(run_accretr, c(recipe, list(bootstrap_n = 20, cores = 2, seed = 1, ...)))[["Mean maximum H2O wt. %"]]
}

test_that("the 2021 Europa mix gives the expected water by number and by mass", {
  number <- europa_water(material_prob_type = "number")
  expect_lt(abs(number - 3.548), 0.063)
  expect_lt(abs(europa_water(material_prob_type = "mass") - 3.978), 0.063)
  expect_identical(europa_water(), number)
})

test_that("particles chosen by mass supply the requested mass fractions", {
  ice_and_CI <- list(list("Ice", Water_ice), list("CI", CI_composition))
  density <- c(Water_ice[14], CI_composition[14])
  ice_mass_fraction <- function(type) prop.table(AccretR_particle_prob(ice_and_CI, c(0.5, 0.5), type)*density)[1]
  expect_equal(ice_mass_fraction("mass"), 0.5)
  expect_equal(ice_mass_fraction("number"), 0.3687, tolerance = 1e-3)
})

test_that("an unknown material_prob_type is rejected", {
  for (bad_type in list("volume", NULL, NA, c("number", "mass"))) {
    expect_error(quick_run(cores = 1, material_prob_type = bad_type), "material_prob_type must be")
  }
})
