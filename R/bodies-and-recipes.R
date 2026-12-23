#' Bodies that AccretR can build
#'
#' The names of this list are the values that the argument `body` of [AccretR()] accepts. Each entry holds a growth track and the radius at which accretion stops.
#'
#' The growth tracks are those of Sotin et al. (2007, Icarus), modified to fit each body. The final radii of the moons and of Ceres are measured values from the JPL Solar System Dynamics site. The two super-Earths stop at twice the radius of the Earth.
#'
#' @format A named list. Each entry has:
#' \describe{
#'   \item{growth_track}{Function that returns the radius of the body in Earth radii for a mass in Earth masses.}
#'   \item{termination_radius_m}{Final radius in meters.}
#' }
#' @examples
#' names(AccretR_body_presets)
#' @include constants.R
#' @export
AccretR_body_presets <- list(
  "Europa"        = list(growth_track = function(mass_ratio) 1.0720*mass_ratio^0.306, termination_radius_m = 1560800),
  "Titan"         = list(growth_track = function(mass_ratio) 1.2705*mass_ratio^0.302, termination_radius_m = 2574730),
  "Enceladus"     = list(growth_track = function(mass_ratio) 1.0709*mass_ratio^0.302, termination_radius_m = 252100),
  "Ceres"         = list(growth_track = function(mass_ratio) 1.0754*mass_ratio^0.306, termination_radius_m = 469600),
  "OceanWorld"    = list(growth_track = function(mass_ratio) 1.2620*mass_ratio^0.275, termination_radius_m = Earth_radius_m*2), # 50 % water, M/M_Earth = 1 to 10.
  "TelluricWorld" = list(growth_track = function(mass_ratio) 1.0000*mass_ratio^0.274, termination_radius_m = Earth_radius_m*2)  # 0.05 % water, M/M_Earth = 1 to 10.
)

#' Complete recipes from published papers
#'
#' Settings of [AccretR()] that reproduce a published model. `AccretR(recipe = "Europa2021")` uses every setting in the recipe, except those that are also given as arguments.
#'
#' `"Europa2021"` is the Europa of Melwani Daswani et al. (2021), <https://doi.org/10.1029/2021GL094143>, with a maximal water content of 3.5 +- 0.6 wt. %.
#'
#' @format A named list. Each entry is a list of arguments of [AccretR()].
#' @examples
#' AccretR_recipes$Europa2021$material_prob
#' @include materials.R
#' @export
AccretR_recipes <- list(
  # Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143, which gives 3.5 +- 0.6 wt. % maximal water. The recipe keeps the chondrite and comet compositions of v2.0.0, whose names end in "_2021" in AccretR_materials.csv. Each material_prob is 1/(distance from Jupiter in AU)^2. The chondrite formation distances are from Desch et al. (2018), https://doi.org/10.3847/1538-4365/aad95f. Runaway growth and the 10 m seed reproduce the published spread. The Supporting Information of the paper describes pebbles instead, which would give a much smaller spread.
  "Europa2021" = list(
    body = "Europa",
    material_list = list(list("CI", AccretR_material(AccretR_materials, "CI_2021")), list("CM", AccretR_material(AccretR_materials, "CM_2021")),
                         list("CV", AccretR_material(AccretR_materials, "CV_2021")), list("Comet", AccretR_material(AccretR_materials, "Comet_67P_2021")),
                         list("CO", AccretR_material(AccretR_materials, "CO_2021")), list("CK", AccretR_material(AccretR_materials, "CK_2021")),
                         list("CR", AccretR_material(AccretR_materials, "CR_2021"))),
    material_prob = c(6.94e-3, 1.73, 2.78, 6.94e-3, 1.93, 2.78, 1.42),
    material_prob_type = "number",
    seed_radius_m = 10,
    particle_radius_fn = function(total_body_radius, n) runif(n, 0.1*total_body_radius, 0.5*total_body_radius)
  )
)
