# Mixes that differ between bodies. The hand calculations are in notes/material-mixes.md.
six_chondrites <- list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition), list("CO", CO_composition), list("CK", CK_composition), list("CR", CR_composition))
mix_2021 <- append(six_chondrites, list(list("Comet", Comet_67P_ice_rich)), after = 3)
distance_2021 <- c(12, 0.76, 0.6, 12, 0.72, 0.6, 0.84) # AU
water_of <- function(materials) vapply(materials, function(material) AccretR_maximal_water(material[[2]][1], material[[2]][9]), numeric(1))

test_that("a function that returns fixed fractions gives the same result as the fractions", {
  fixed <- run_case(list(recipe = "Europa2021"), bootstrap_n = 6, cores = 2, seed = 1)
  from_function <- run_case(list(recipe = "Europa2021", material_prob = function() c(6.94e-3, 1.73, 2.78, 6.94e-3, 1.93, 2.78, 1.42)), bootstrap_n = 6, cores = 2, seed = 1)
  added <- grepl("percentile", names(from_function))
  expect_identical(from_function[!added], fixed)
  expect_identical(sum(added), 2L*24L) # 17 elements and 7 other quantities
})

test_that("every body gets its own mix, which does not depend on the number of cores", {
  # Every body is pure CI or pure CM, so the water shows which one was drawn.
  one_material <- function() sample(c(1, 0))
  run <- function(cores, seed) numeric_results(quick_run(material_list = six_chondrites[1:2], material_prob = one_material, cores = cores, seed = seed))
  expect_identical(run(1, seed = 3), run(3, seed = 3))
  expect_false(identical(run(1, seed = 3), run(1, seed = 4)))
  water <- run_accretr(body = "Enceladus", particle_radius_fn = runaway_growth, material_list = six_chondrites[1:2], material_prob = one_material, bootstrap_n = 20, cores = 2, seed = 3)
  expect_equal(water[["2.5th percentile maximum H2O wt. %"]], 10.295, tolerance = 1e-4)
  expect_equal(water[["97.5th percentile maximum H2O wt. %"]], 16.559, tolerance = 1e-4)
})

test_that("the distance rule gives 1/d^2, and the width is the spread of ln(d)", {
  expect_equal(AccretR_distance_rule(distance_2021, width = 0)(), 1/distance_2021^2)
  set.seed(1)
  draw <- AccretR_distance_rule(distance_2021, width = 0.2)
  n <- 20000
  log_factor <- log(replicate(n, draw())*distance_2021^2)/-2 # One row per material, one column per draw
  expect_lt(max(abs(rowMeans(log_factor))), 4*0.2/sqrt(n))
  expect_lt(max(abs(apply(log_factor, 1, sd) - 0.2)), 4*0.2/sqrt(2*n))
  expect_lt(max(abs(cor(t(log_factor))[upper.tri(diag(7))])), 4/sqrt(n)) # The distances vary independently.
})

test_that("any mix has the mean and spread calculated by hand", {
  set.seed(1)
  n <- 20000
  fractions <- replicate(n, AccretR_any_mix(6)())
  expect_equal(colSums(fractions), rep(1, n))
  water <- colSums(fractions*water_of(six_chondrites))
  expect_lt(abs(mean(water) - 6.095), 4*2.099/sqrt(n))
  expect_lt(abs(sd(water) - 2.099), 4*2.099/sqrt(2*n))
})

test_that("bodies from any mix have the mean and spread calculated by hand", {
  bodies <- 200
  result <- run_accretr(body = "Europa", material_list = six_chondrites, material_prob = AccretR_any_mix(6), material_prob_type = "mass", bootstrap_n = bodies, cores = 2, seed = 1)
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 6.095), 4*2.099/sqrt(bodies))
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - 2.099), 4*2.099/sqrt(2*bodies))
})

test_that("bodies from the distance rule have the mean and spread calculated by hand", {
  bodies <- 200
  # The comet has no nickel.
  expect_warning(result <- run_accretr(body = "Europa", material_list = mix_2021, material_prob = AccretR_distance_rule(distance_2021, width = 0.2), bootstrap_n = bodies, cores = 2, seed = 1), "Ni: no value for Comet")
  # The hand calculation is a first-order one. The second limit allows for the difference of 0.015 between it and 0.2 as the width.
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 3.393), 4*0.425/sqrt(bodies) + 0.015)
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - 0.425), 4*0.425/sqrt(2*bodies) + 0.02)
})

test_that("missing values are found in mixes that differ between bodies", {
  # Bodies are only CM, or only a CM without Ni, Cr, Mn and P. The third material is never used, so it is not in the warning.
  materials <- list(list("CM", CM_composition), list("Part", CM_composition[1:15]), list("Unused", CM_composition[1:15]))
  first_or_second <- function() c(sample(c(1, 0)), 0)
  expect_warning(result <- run_accretr(body = "Enceladus", particle_radius_fn = runaway_growth, material_list = materials, material_prob = first_or_second, bootstrap_n = 20, cores = 2, seed = 1), "Ni: no value for Part \\(")
  share <- result[["Mean mass share without Ni value (%)"]]
  expect_equal(result[["Mean Ni wt. %"]], 1.252*(1 - share/100), tolerance = 1e-4)
  expect_equal(share/5, round(share/5)) # A whole number of the 20 bodies

  # If no body contains a value, the result is NA.
  result <- quick_run(material_list = materials, material_prob = function() c(0, runif(2)), cores = 2, seed = 1)
  expect_true(all(is.na(unlist(result[paste(c("Mean", "Median", "2.5th percentile"), "Ni wt. %")]))))
})

test_that("fractions that cannot be used are rejected", {
  mix <- six_chondrites[1:2]
  for (bad in list(c(1, NA), c(1, -1), c(0, 0), c(1, Inf), c("1", "1"))) {
    expect_error(quick_run(material_list = mix, material_prob = bad, cores = 1), "must contain finite numbers")
    expect_error(quick_run(material_list = mix, material_prob = eval(bquote(function() .(bad))), cores = 1), "must contain finite numbers")
  }
  expect_error(quick_run(material_list = mix, material_prob = AccretR_any_mix(3), material_prob_type = "mass", cores = 1), "same length as material_list \\(2 entries\\)")
  expect_error(quick_run(material_list = mix, material_prob = AccretR_any_mix(2), cores = 1), "needs material_prob_type = \"mass\"")
  expect_error(AccretR_distance_rule(distance_2021), "width must be")
  expect_error(AccretR_distance_rule(distance_2021, -0.1), "width must be")
  expect_error(AccretR_distance_rule(c(1, 0), 0.2), "distance above zero")
  expect_error(AccretR_any_mix(2.5), "whole number")
})
