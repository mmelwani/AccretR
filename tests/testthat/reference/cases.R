# Small runs whose v2.0.0 results are saved in v2.0.0.csv. Shared by make_reference.R, which writes that file, and test-reference.R, which checks against it. Between them the cases use all six bodies and all eight materials.

# Copied from AccretR.R in v2.0.0, commit f599d99.
v2_materials <- list(
  CI_composition = c(2.006,3.543,9.714,0.855,10.895,5.448,0.928,19.000,46.737,0.505,0.057,0.012,0.300,1570,500),
  CM_composition = c(1.428,2.244,11.733,1.153,12.957,2.755,1.316,21.731,44.073,0.398,0.038,0.019,0.155,2270,500),
  CV_composition = c(0.287,0.544,14.679,1.725,16.116,2.258,1.889,24.123,37.980,0.349,0.037,0.005,0.008,2970,500),
  Comet_67P = c(11.283,26.814,0.985,0.178,10.434,1.789,0.082,6.035,40.652,0.696,0.031,0.001,1.021,533,1000),
  CO_composition = c(0.071,0.447,14.727,1.422,16.047,2.234,1.605,25.391,37.578,0.427,0.037,0.006,0.009,3100,500),
  CK_composition = c(0.285,0.224,14.942,1.494,16.060,1.728,1.728,23.379,39.802,0.315,0.029,0.005,0.008,2900,500),
  CR_composition = c(0.319,2.038,13.961,1.172,15.286,1.936,1.315,24.254,39.280,0.336,0.032,0.007,0.063,3110,500),
  Water_ice = c(11.191,0,0,0,0,0,0,0,88.809,0,0,0,0,916.9,1800)
)

runaway_growth <- function(r) runif(1, 0.1*r, 0.5*r)   # Type A in AccretR.R
embryos_100km <- function(r) runif(1, 0.5, 1.5)*100000 # Type D in AccretR.R, the default

# The recipe behind the 3.5 +- 0.6 wt. % maximal water in Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143
europa_2021_recipe <- function() list(
  body = "Europa",
  material_list = list(list("CI", v2_materials$CI_composition), list("CM", v2_materials$CM_composition), list("CV", v2_materials$CV_composition), list("Comet", v2_materials$Comet_67P),
                       list("CO", v2_materials$CO_composition), list("CK", v2_materials$CK_composition), list("CR", v2_materials$CR_composition)),
  material_prob = c(6.94e-3, 1.73, 2.78, 6.94e-3, 1.93, 2.78, 1.42),
  seed_radius_m = 10,
  particle_radius_fn = runaway_growth
)

reference_cases <- function() {
  ice_and_CI <- function(body, ...) list(body = body, material_list = list(list("Ice", v2_materials$Water_ice), list("CI", v2_materials$CI_composition)),
                                   particle_radius_fn = runaway_growth, bootstrap_n = 5, ...)
  list(
    europa_2021          = c(europa_2021_recipe(), list(bootstrap_n = 10, seed = 1)),
    europa_CI_CM_67P     = list(body = "Europa",
                                material_list = list(list("CI", v2_materials$CI_composition), list("CM", v2_materials$CM_composition), list("Comet", v2_materials$Comet_67P)),
                                material_prob = c(6.94e-3, 1.73, 4.0e-3),
                                particle_radius_fn = embryos_100km, bootstrap_n = 3, seed = 2),
    titan                = ice_and_CI("Titan", T_nebula = 50, seed = 3),
    enceladus            = ice_and_CI("Enceladus", seed = 4),
    ceres                = ice_and_CI("Ceres", T_nebula = 150, seed = 5),
    ocean_world          = ice_and_CI("OceanWorld", seed = 6),
    telluric_world       = ice_and_CI("TelluricWorld", seed = 7)
  )
}

# "Workers used" and "Elapsed time" describe the machine, not the body.
numeric_results <- function(result) unlist(result[!names(result) %in% c("Workers used", "Elapsed time")])
