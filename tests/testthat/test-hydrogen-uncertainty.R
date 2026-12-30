# Hydrogen that differs between bodies. The hand calculations are in notes/hydrogen-uncertainty.md.
six_chondrites <- list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition), list("CO", CO_composition), list("CK", CK_composition), list("CR", CR_composition))
mix_2021 <- append(six_chondrites, list(list("Comet", Comet_67P_ice_rich)), after = 3)
fractions_2021 <- 1/c(12, 0.76, 0.6, 12, 0.72, 0.6, 0.84)^2
elements_of <- function(composition) setNames(composition[c(1:13, 16:19)], AccretR_elements)
uncertainties_of <- function(entries) AccretR_hydrogen_uncertainties(entries, AccretR_complete_materials(entries))

test_that("adding or removing water gives the composition calculated by hand", {
  CM <- elements_of(CM_composition)
  drier <- AccretR_set_hydrogen(CM, 1)
  expect_equal(drier[["H"]], 1)
  expect_equal(drier[["O"]], 41.78556, tolerance = 1e-6)
  expect_equal(drier[["C"]], 2.359191, tolerance = 1e-6)
  expect_equal(AccretR_set_hydrogen(CM, CM[["H"]]), CM)
  for (hydrogen in c(0, 0.01, 0.5, 2, 10)) {
    changed <- AccretR_set_hydrogen(CM, hydrogen)
    expect_equal(changed[["H"]], hydrogen)
    expect_equal(sum(changed), sum(CM), tolerance = 1e-5) # The rounded values add up to 100 within 0.002.
    others <- setdiff(AccretR_elements, c("H", "O"))
    expect_equal(changed[others]/CM[others], setNames(rep(changed[["Fe"]]/CM[["Fe"]], 15), others))
  }
})

test_that("the uncertainties are those of the data file", {
  expect_equal(uncertainties_of(six_chondrites), list(c(min = 0.947, max = 1.853), c(min = 0.837, max = 1.152), c(min = 0.03, max = 0.281), c(min = 0.1, max = 0.546), c(min = 0.013, max = 0.114), c(sd = 0.087)))
  # The elements identify a material. Its name and density do not matter, but another composition has no uncertainty.
  denser <- replace(CM_composition, 14, 3000)
  other <- replace(CM_composition, 1, 1.2)
  expect_equal(uncertainties_of(list(list("Mine", denser), list("CM", other), list("CM", other, hydrogen = c(sd = 0.2)), list("CM", CM_composition, hydrogen = c(min = 0, max = 2)))),
               list(c(min = 0.837, max = 1.152), NULL, c(sd = 0.2), c(min = 0, max = 2)))
  fixed <- list(list("Ice", Water_ice), list("Comet", Comet_67P_ice_rich), list("Comet", Comet_67P_dust_rich), list("CM", AccretR_material(AccretR_materials, "CM_2021")))
  expect_true(all(lengths(uncertainties_of(fixed)) == 0))
})

test_that("the draws have the mean and spread calculated by hand", {
  composition <- vapply(six_chondrites, function(material) elements_of(material[[2]]), numeric(17))
  uncertainties <- uncertainties_of(six_chondrites)
  set.seed(1)
  n <- 20000
  hydrogen <- replicate(n, AccretR_vary_hydrogen(composition, uncertainties)["H", ])
  water <- hydrogen*8.936484
  spread <- c(2.3372, 0.8126, 0.6475, 1.1506, 0.2606, 0.7775)
  expect_lt(max(abs(rowMeans(water) - c(12.511, 8.887, 1.390, 2.886, 0.567, 3.762))/spread), 4/sqrt(n))
  expect_lt(max(abs(apply(water, 1, sd)/spread - 1)), 4/sqrt(2*n))
  expect_true(all(hydrogen[3, ] > 0.03 & hydrogen[3, ] < 0.281))
  expect_true(all(hydrogen[5, ] > 0.013 & hydrogen[5, ] < 0.114))
  expect_lt(max(abs(cor(t(hydrogen))[upper.tri(diag(6))])), 4/sqrt(n)) # The materials vary independently.
  # Draws of 0 or less are repeated.
  wide <- replicate(2000, AccretR_vary_hydrogen(composition[, 4, drop = FALSE], list(c(sd = 0.3)))["H", 1])
  expect_gt(min(wide), 0)
})

test_that("Europa has the mean and spread calculated by hand", {
  bodies <- 200
  expect_message(expect_warning(result <- run_accretr(body = "Europa", material_list = mix_2021, material_prob = fractions_2021, vary_hydrogen = TRUE, bootstrap_n = bodies, cores = 2, seed = 1), "Ni: no value for Comet"),
                 "stays fixed, because they have no uncertainty: Comet\n")
  # The number of particles adds a standard deviation of 0.064 to the 0.330 from hydrogen.
  spread <- sqrt(0.330^2 + 0.064^2)
  expect_lt(abs(result[["Mean maximum H2O wt. %"]] - 2.777), 4*spread/sqrt(bodies))
  expect_lt(abs(result[["Standard deviation maximum H2O wt. %"]] - spread), 4*spread/sqrt(2*bodies))
  expect_lt(result[["2.5th percentile maximum H2O wt. %"]], result[["97.5th percentile maximum H2O wt. %"]])
})

test_that("only the composition and the values that depend on it change", {
  run <- function(...) quick_run(material_list = six_chondrites, material_prob = rep(1, 6), seed = 2, ...)
  fixed <- run(cores = 1)
  varied <- run(cores = 1, vary_hydrogen = TRUE)
  same <- c("number of particles", "total body radius (m)", "total body mass (kg)", "body bulk density", "accretion energy (J)")
  same <- c(outer(c("Median", "Mean", "Standard deviation"), same, paste))
  expect_identical(varied[same], fixed[same])
  expect_false(varied[["Mean H wt. %"]] == fixed[["Mean H wt. %"]])
  # The result does not depend on the number of cores, and FALSE is the default.
  expect_identical(numeric_results(run(cores = 3, vary_hydrogen = TRUE)), numeric_results(varied))
  expect_identical(numeric_results(run(cores = 1, vary_hydrogen = FALSE)), numeric_results(fixed))
})

test_that("hydrogen varies together with mixes that differ between bodies", {
  run <- function(...) quick_run(material_list = six_chondrites, cores = 2, seed = 2, ...)
  any_mix <- list(material_prob = AccretR_any_mix(6), material_prob_type = "mass")
  distance_rule <- list(material_prob = AccretR_jupiter_distance_rule(c(12, 0.76, 0.6, 0.72, 0.6, 0.84), width = 0.2))
  for (mix in list(any_mix, distance_rule)) {
    fixed <- do.call(run, mix)
    varied <- do.call(run, c(mix, vary_hydrogen = TRUE))
    expect_identical(names(varied), names(fixed))
    expect_identical(varied[["Mean total body mass (kg)"]], fixed[["Mean total body mass (kg)"]])
    expect_false(varied[["Mean maximum H2O wt. %"]] == fixed[["Mean maximum H2O wt. %"]])
  }
})

test_that("uncertainties that cannot be used are rejected", {
  run <- function(composition, hydrogen) quick_run(material_list = list(list("Mine", composition, hydrogen = hydrogen)), material_prob = 1, vary_hydrogen = TRUE, cores = 1)
  for (bad in list(0.1, c(sd = 0), c(sd = NA), c(sd = 12), c(sd = "1"), c(min = 1, max = 0.5), c(min = -1, max = 1), c(min = 1, max = 12), c(max = 1, min = 0.5), c(sd = 1, max = 2))) {
    expect_error(run(CM_composition, bad), "hydrogen uncertainty of 'Mine' must be")
  }
  expect_error(run(replace(CM_composition, 9, 5), c(sd = 0.1)), "too little oxygen")
  expect_error(run(replace(CM_composition, 1, 12), c(sd = 0.1)), "too little oxygen")
  for (bad in list(NA, "yes", 1, c(TRUE, TRUE))) expect_error(quick_run(vary_hydrogen = bad, cores = 1), "vary_hydrogen must be TRUE or FALSE")
})
