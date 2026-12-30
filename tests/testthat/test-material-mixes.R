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
  expect_equal(AccretR_jupiter_distance_rule(distance_2021, width = 0)(), 1/distance_2021^2)
  set.seed(1)
  draw <- AccretR_jupiter_distance_rule(distance_2021, width = 0.2)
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
  expect_lt(abs(mean(water) - 5.690), 4*2.221/sqrt(n))
  expect_lt(abs(sd(water) - 2.221), 4*2.221/sqrt(2*n))
})

test_that("bodies from any mix have the mean and spread calculated by hand", {
  bodies <- 200
  result <- run_accretr(body = "Europa", material_list = six_chondrites, material_prob = AccretR_any_mix(6), material_prob_type = "mass", bootstrap_n = bodies, cores = 2, seed = 1)
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 5.690), 4*2.221/sqrt(bodies))
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - 2.221), 4*2.221/sqrt(2*bodies))
})

test_that("bodies from the distance rule have the mean and spread calculated by hand", {
  bodies <- 200
  # The comet has no nickel.
  expect_warning(result <- run_accretr(body = "Europa", material_list = mix_2021, material_prob = AccretR_jupiter_distance_rule(distance_2021, width = 0.2), bootstrap_n = bodies, cores = 2, seed = 1), "Ni: no value for Comet")
  # Expected values from one million draws of the distances with the equations of the note, without AccretR.
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 2.774), 4*0.507/sqrt(bodies))
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - 0.507), 4*0.507/sqrt(2*bodies))
})

# The calculations by hand are in notes/supply-delivery-mixes.md.
europa_reservoirs <- c("outer", rep("inner", 5), "outer") # The six chondrites and the comet
europa_materials <- append(six_chondrites, list(list("Comet", Comet_67P_ice_rich)))
europa_mix <- AccretR_supply_delivery(europa_reservoirs, supply = list(inner = 1, outer = c(2, 5)), delivery = list(inner = 1, outer = c(1/49, 1/3)))

test_that("fixed supply and delivery give the fractions of the reservoirs", {
  outer_fraction <- function(supply, delivery) {
    fractions <- AccretR_supply_delivery(europa_reservoirs, supply, delivery)()
    expect_equal(sum(fractions), 1)
    sum(fractions[europa_reservoirs == "outer"])
  }
  # Calculated by hand for a supply of sqrt(10)
  expect_equal(outer_fraction(list(inner = 1, outer = sqrt(10)), list(inner = 1, outer = 1/3)), 0.5132, tolerance = 1e-4)
  expect_equal(outer_fraction(list(inner = 1, outer = sqrt(10)), list(inner = 1, outer = 1/49)), 0.0606, tolerance = 1e-3)
  # Only ratios matter, and the order of the reservoirs does not.
  expect_equal(outer_fraction(list(outer = 7*sqrt(10), inner = 7), list(inner = 1, outer = 1/3)), 0.5132, tolerance = 1e-4)
  expect_identical(outer_fraction(list(inner = 1, outer = 3), list(inner = 1, outer = 0)), 0)
})

test_that("supply and delivery have the mean and spread calculated by hand", {
  set.seed(1)
  n <- 20000
  fractions <- replicate(n, europa_mix())
  expect_equal(colSums(fractions), rep(1, n))
  water <- colSums(fractions*water_of(europa_materials))
  expect_lt(abs(mean(water) - 9.078), 4*3.865/sqrt(n))
  expect_equal(sd(water), 3.865, tolerance = 0.03)
  outer <- colSums(fractions[europa_reservoirs == "outer", ])
  ratio <- log(outer/(1 - outer)) # ln(supply x delivery), the sum of two uniform variables
  expect_true(all(ratio >= log(2/49) & ratio <= log(5/3)))
  expect_lt(abs(mean(ratio) - (log(2/49) + log(5/3))/2), 4*sd(ratio)/sqrt(n))
  expect_equal(sd(ratio), sqrt((log(5/2)^2 + log(49/3)^2)/12), tolerance = 0.03)
})

test_that("bodies from supply and delivery have the mean and spread calculated by hand, for any number of cores", {
  bodies <- 200
  run <- function(cores) suppressWarnings(run_accretr(body = "Europa", material_list = europa_materials, material_prob = europa_mix, material_prob_type = "mass", bootstrap_n = bodies, cores = cores, seed = 1)) # The comet has no nickel.
  result <- run(2)
  expect_identical(numeric_results(result), numeric_results(run(3)))
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 9.078), 4*3.865/sqrt(bodies))
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - 3.865), 4*3.865/sqrt(2*bodies))
})

test_that("supply and delivery that cannot be used are rejected", {
  one <- list(inner = 1, outer = 1)
  make <- function(supply = one, delivery = one, reservoir = c("inner", "outer")) AccretR_supply_delivery(reservoir, supply, delivery)
  expect_error(make(reservoir = c("inner", NA)), "name of a reservoir")
  expect_error(make(supply = list(inner = 1)), "supply must be a named list")
  expect_error(make(delivery = c(inner = 1, outer = 1)), "delivery must be a named list")
  expect_error(make(delivery = list(inner = 1, outer = c(1, 2, 3))), "delivery of outer must be one number or two limits")
  expect_error(make(supply = list(inner = 1, outer = -1)), "not negative")
  expect_error(make(supply = list(inner = 1, outer = c(3, 2))), "upper limit that is not smaller")
  expect_error(make(delivery = list(inner = 1, outer = c(0, 1))), "lower limit above zero")
  expect_error(make(supply = list(inner = 1, outer = 0), delivery = list(inner = 0, outer = 1)), "both a supply and a delivery above zero")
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
  expect_error(AccretR_jupiter_distance_rule(distance_2021), "width must be")
  expect_error(AccretR_jupiter_distance_rule(distance_2021, -0.1), "width must be")
  expect_error(AccretR_jupiter_distance_rule(c(1, 0), 0.2), "distance above zero")
  expect_error(AccretR_any_mix(2.5), "whole number")
  outer_inner <- AccretR_supply_delivery(c("outer", "inner"), supply = list(inner = 1, outer = 3), delivery = list(inner = 1, outer = 0.1))
  expect_error(quick_run(material_list = mix, material_prob = outer_inner, cores = 1), "needs material_prob_type = \"mass\"")
})
