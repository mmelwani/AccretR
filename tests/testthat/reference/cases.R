# Small runs whose v2.0.0 results are saved in v2.0.0.csv. Shared by make_reference.R, which writes that file, and test-reference.R, which checks against it. Between them the cases use all six bodies and all eight materials.

runaway_growth <- function(r) runif(1, 0.1*r, 0.5*r)   # Type A in AccretR.R
embryos_100km <- function(r) runif(1, 0.5, 1.5)*100000 # Type D in AccretR.R, the default

# The recipe behind the 3.5 +- 0.6 wt. % maximal water in Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143
europa_2021_recipe <- function() list(
  body = "Europa",
  material_list = list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition), list("Comet", Comet_67P),
                       list("CO", CO_composition), list("CK", CK_composition), list("CR", CR_composition)),
  material_prob = c(6.94e-3, 1.73, 2.78, 6.94e-3, 1.93, 2.78, 1.42),
  seed_radius_m = 10,
  particle_radius_fn = runaway_growth
)

reference_cases <- function() {
  ice_and_CI <- function(body, ...) list(body = body, particle_radius_fn = runaway_growth, bootstrap_n = 5, ...)
  list(
    europa_2021          = c(europa_2021_recipe(), list(bootstrap_n = 10, seed = 1)),
    europa_CI_CM_67P     = list(body = "Europa",
                                material_list = list(list("CI", CI_composition), list("CM", CM_composition), list("Comet", Comet_67P)),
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
