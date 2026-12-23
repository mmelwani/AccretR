# AccretR, a program to calculate the composition of an icy ocean world using the building blocks of our solar system.
# Copyright (C) 2022 Mohit Melwani Daswani

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# Author contact details:
# Mohit Melwani Daswani
# melwani.mohit@gmail.com
# Latest update: 17th September 2026.

# Invariant physical constants:
Earth_mass_kg <- 5.972e+24
Earth_radius_m <- 6371e+3
G <- 6.67408e-11
H2O_LHV <- 2260e+3 # J/kg Latent heat of vaporization of water (Datt et al., 2014)
H2O_LHF <- 334e+3 # J/kg Latent heat of fusion of water (Datt et al., 2014)
H2O_Cp <- 4184 # J/Kg/K Specific heat capacity of water
H2O_T_melt <- 273.15 # K Melting temperature of water ice
H2O_T_vap <- 2214/(8.771 - log10(750.062)) # K (375.5) Temperature at which the vapor pressure of water is 1 bar (750.062 mmHg), from Lunine and Stevenson (1982), Equation 23. The pressure of 1 bar is an assumption, because AccretR does not model an atmosphere.
H_molar_mass <- 1.00794 # g/mol
O_molar_mass <- 15.999 # g/mol
H2O_molar_mass <- 2*H_molar_mass + O_molar_mass

# Folder of this script while source() runs it, whatever the working directory. When the lines are run one by one, there is no source() call to ask, so the working directory is used.
AccretR_script_folder <- function(){
  for (frame in rev(sys.frames())) {
    # source() keeps the path it was given in `ofile`. With chdir = TRUE it has already moved to the folder of the script.
    script <- get0("ofile", envir = frame, inherits = FALSE)
    if (is.character(script)) return(if (isTRUE(get0("chdir", envir = frame, inherits = FALSE))) getwd() else dirname(script))
  }
  getwd()
}

# Read the material data file. It has one row per material and quantity, described in notes/material-data-file.md.
AccretR_read_materials <- function(file){
  if (!file.exists(file)) {
    stop("The material data file was not found: ", file, ". Keep AccretR_materials.csv in the same folder as AccretR.R.", call. = FALSE)
  }
  lines <- readLines(file, encoding = "UTF-8", warn = FALSE)
  lines[1] <- sub("^\xef\xbb\xbf", "", lines[1], useBytes = TRUE) # Excel starts a "CSV UTF-8" file with a byte order mark
  read.csv(text = lines, colClasses = c(value = "numeric", uncertainty = "numeric"))
}

# Elements that a material may lack. notes/nickel-chromium-manganese-phosphorus.md explains how missing values are treated.
AccretR_optional_elements <- c("Ni", "Cr", "Mn", "P")

# Values of one material in the order that AccretR() expects: 13 elements in wt. %, density in kg/m^3, heat capacity in J/(kg K), then Ni, Cr, Mn and P in wt. %. The last four are NA if the file has no value for them.
AccretR_material <- function(materials, name){
  units <- c(H = "wt. %", C = "wt. %", Mg = "wt. %", Al = "wt. %", Si = "wt. %", S = "wt. %", Ca = "wt. %", Fe = "wt. %", O = "wt. %",
             Na = "wt. %", K = "wt. %", Cl = "wt. %", N = "wt. %", density = "kg/m^3", heat_capacity = "J/(kg K)",
             Ni = "wt. %", Cr = "wt. %", Mn = "wt. %", P = "wt. %")
  rows <- materials[materials$material == name, ]
  optional <- names(units) %in% AccretR_optional_elements
  complete <- !anyDuplicated(rows$quantity) && all(rows$quantity %in% names(units)) && identical(rows$unit, unname(units[rows$quantity]))
  rows <- rows[match(names(units), rows$quantity), ]
  if (!complete || anyNA(rows$value[!optional])) {
    stop("AccretR_materials.csv must give ", name, " exactly one value, in the expected unit, for each of: ", paste(names(units)[!optional], collapse = ", "),
         ". ", paste(AccretR_optional_elements, collapse = ", "), " may be blank or left out, but not repeated.", call. = FALSE)
  }
  rows$quantity <- names(units)
  allowed <- (optional & is.na(rows$value)) | (is.finite(rows$value) & (rows$value > 0 | (rows$value == 0 & rows$unit == "wt. %")))
  if (!all(allowed)) {
    stop("AccretR_materials.csv has a value out of range for ", name, ": ", paste(rows$quantity[!allowed], collapse = ", "),
         ". Values must be finite. Elements cannot be negative, and density and heat capacity must be above zero.", call. = FALSE)
  }
  rows$value
}

# Building materials. Values, units and sources are in AccretR_materials.csv. Pass any combination of these into AccretR()'s material_list argument to build a body out of them.
AccretR_materials <- AccretR_read_materials(file.path(AccretR_script_folder(), "AccretR_materials.csv"))
CI_composition <- AccretR_material(AccretR_materials, "CI")
CM_composition <- AccretR_material(AccretR_materials, "CM")
CV_composition <- AccretR_material(AccretR_materials, "CV")
Comet_67P_ice_rich <- AccretR_material(AccretR_materials, "Comet_67P_ice_rich") # 3 parts dust to 1 part ice by mass
Comet_67P_dust_rich <- AccretR_material(AccretR_materials, "Comet_67P_dust_rich") # 7 parts dust to 1 part ice by mass
CO_composition <- AccretR_material(AccretR_materials, "CO")
CK_composition <- AccretR_material(AccretR_materials, "CK")
CR_composition <- AccretR_material(AccretR_materials, "CR")
Ryugu <- AccretR_material(AccretR_materials, "Ryugu")
Bennu <- AccretR_material(AccretR_materials, "Bennu")
Water_ice <- AccretR_material(AccretR_materials, "Water_ice")

# Growth-track and termination-radius presets, keyed by body name (Sotin et al. 2007, Icarus, modified to fit specific bodies; termination radii from the JPL SSD Planetary Satellites Physical Parameters site). Pass one of these names as AccretR()'s `body` argument: growth track and termination radius are looked up together so they can't get out of sync with each other.
AccretR_body_presets <- list(
  "Europa"        = list(growth_track = function(mass_ratio) 1.0720*mass_ratio^0.306, termination_radius_m = 1560800),
  "Titan"         = list(growth_track = function(mass_ratio) 1.2705*mass_ratio^0.302, termination_radius_m = 2574730),
  "Enceladus"     = list(growth_track = function(mass_ratio) 1.0709*mass_ratio^0.302, termination_radius_m = 252100),
  "Ceres"         = list(growth_track = function(mass_ratio) 1.0754*mass_ratio^0.306, termination_radius_m = 469600),
  "OceanWorld"    = list(growth_track = function(mass_ratio) 1.2620*mass_ratio^0.275, termination_radius_m = Earth_radius_m*2), # 50 % water, M/M_Earth = 1 to 10.
  "TelluricWorld" = list(growth_track = function(mass_ratio) 1.0000*mass_ratio^0.274, termination_radius_m = Earth_radius_m*2)  # 0.05 % water, M/M_Earth = 1 to 10.
)

# Complete recipes from published papers. AccretR(recipe = "Europa2021") uses every setting listed here, except those that are also given as arguments.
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
    particle_radius_fn = function(total_body_radius) runif(1, 0.1*total_body_radius, 0.5*total_body_radius)
  )
)

# One independent L'Ecuyer-CMRG random number stream per body, derived from `seed`. Because a stream belongs to a body and not to a worker, results do not depend on how many workers there are or which worker builds which body. Leaves the session's random number generator on L'Ecuyer-CMRG, so call it only where AccretR_session_restorer() will undo that.
AccretR_body_streams <- function(seed, n){
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  streams <- vector("list", n)
  stream <- .Random.seed
  for (i in seq_len(n)) {
    streams[[i]] <- stream
    stream <- parallel::nextRNGStream(stream)
  }
  streams
}

# Record the session's random number generator state and registered foreach backend, and return a function that puts both back. foreach has no public way to read back or clear the registered backend, so this uses its internal registry (.foreachGlobals).
AccretR_session_restorer <- function(){
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  registry <- get(".foreachGlobals", envir = asNamespace("foreach"))
  old_backend <- as.list(registry, all.names = TRUE)
  function(){
    suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3])) # R warns whenever the pre-3.6 "Rounding" sampler is selected
    if (is.null(old_seed)) {
      rm(list = intersect(".Random.seed", ls(globalenv(), all.names = TRUE)), envir = globalenv())
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
    rm(list = ls(registry, all.names = TRUE), envir = registry)
    list2env(old_backend, envir = registry)
  }
}

# Check a material_list, and give every material 19 numbers. A material with 15 numbers has no value for Ni, Cr, Mn and P.
AccretR_complete_materials <- function(material_list){
  lapply(material_list, function(material) {
    values <- as.numeric(material[[2]])
    if (!length(values) %in% c(15, 19)) {
      stop("Material '", material[[1]], "' must have 15 numbers (13 elements, density and heat capacity) or 19, with Ni, Cr, Mn and P last. It has ", length(values), ".", call. = FALSE)
    }
    if (anyNA(values[1:15])) stop("Material '", material[[1]], "' has a missing value. Only Ni, Cr, Mn and P may be missing.", call. = FALSE)
    list(material[[1]], c(values, rep(NA_real_, 19 - length(values))))
  })
}

# Text of the warning about elements that are lower limits, or NULL if there are none. missing_share is the mean share of the body's mass without a value, in %, for each optional element.
AccretR_missing_value_warning <- function(material_list, material_prob, missing_share, tracked){
  lower_limit <- names(which(tracked & missing_share > 0))
  if (length(lower_limit) == 0) return(NULL)
  lines <- vapply(lower_limit, function(element) {
    lacks <- material_prob > 0 & vapply(material_list, function(material) is.na(material[[2]][15 + match(element, AccretR_optional_elements)]), logical(1))
    paste0(element, ": no value for ", paste(vapply(material_list[lacks], `[[`, character(1), 1), collapse = ", "), " (", signif(missing_share[[element]], 3), "% of the mass on average)")
  }, character(1))
  paste0("These elements are lower limits, and the other elements are slightly too high:\n", paste(lines, collapse = "\n"))
}

# Probability that a particle is made of each material. Particle size does not depend on material, so a mass fraction becomes a number fraction when divided by density. sample() normalizes the result.
AccretR_particle_prob <- function(material_list, material_prob, material_prob_type){
  if (material_prob_type == "number") return(material_prob)
  density <- vapply(material_list, function(material) material[[2]][14], numeric(1)) # kg/m^3
  material_prob/density
}

# Maximal water in wt. %, from bulk hydrogen and oxygen in wt. %. Water needs 2 H for every O, so the scarcer element sets the limit. All oxygen counts as available, including the oxygen in silicates.
AccretR_maximal_water <- function(H_wt_perc, O_wt_perc){
  pmin(H_wt_perc*H2O_molar_mass/(2*H_molar_mass), O_wt_perc*H2O_molar_mass/O_molar_mass)
}

# Surface temperature of an accreting body in K, from Lunine and Stevenson (1982), Equation 25, https://doi.org/10.1016/0019-1035(82)90166-X. The impact energy is that of particles in Keplerian orbit at the surface, G*M/(2*R) per kilogram. It is an upper limit for that impact energy, because no heat is lost by radiation.
#   mass, radius        Current mass (kg) and radius (m) of the body.
#   heat_capacity       Mean specific heat capacity of the accreted material, in J/kg/K.
#   water_mass_fraction Mass fraction of water in the accreted material, from 0 to 1.
#   T_nebula            Disk temperature, in K.
AccretR_surface_temperature <- function(mass, radius, heat_capacity, water_mass_fraction, T_nebula){
  density <- mass/(4/3*pi*radius^3)
  temperature <- T_nebula + 2*pi/3*G*density*radius^2/heat_capacity
  # Melting and then vaporization cool the surface once it is warm enough for each. Neither can cool it below the temperature at which it happens.
  if (temperature > H2O_T_melt) temperature <- max(H2O_T_melt, temperature - water_mass_fraction*H2O_LHF/H2O_Cp)
  if (temperature > H2O_T_vap) temperature <- max(H2O_T_vap, temperature - water_mass_fraction*H2O_LHV/H2O_Cp)
  temperature
}

# AccretR() builds a body particle-by-particle via Monte Carlo accretion, bootstrapping `bootstrap_n` full-body realizations to report summary statistics and histograms.
#
# Arguments:
#   body               Name of a preset in AccretR_body_presets (growth track + termination radius, kept in sync automatically). One of "Europa", "Titan", "Enceladus", "Ceres", "OceanWorld", "TelluricWorld". Default "OceanWorld".
#   material_list      List of list(name, composition_vector) building blocks to accrete from. A composition_vector has 15 numbers (H, C, Mg, Al, Si, S, Ca, Fe, O, Na, K, Cl and N in wt. %, density in kg/m^3 and heat capacity in J/kg/K), or 19 with Ni, Cr, Mn and P in wt. % last. NA marks a missing value of the last four. Default: 50/50 water ice + CI chondrite.
#                       Example (Europa built from CI + CM chondrites + comet 67P):
#                         material_list = list(list("CI", CI_composition), list("CM", CM_composition), list("Comet", Comet_67P_ice_rich))
#   material_prob      Fraction of each entry of material_list, by number of particles or by mass according to material_prob_type (must be the same length as material_list; normalized automatically).
#                       Example for the material_list above. Each probability is 1/(distance from Jupiter in AU)^2, as in Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143. The CI and CM formation distances are from Desch et al. (2018), https://doi.org/10.3847/1538-4365/aad95f. The comet is assumed to form 15 to 30 AU from the Sun.
#                         material_prob = c(6.94e-3, 1.73, runif(1, 1.37e-3, 6.94e-3))
#   seed_radius_m      Starting ("seed") body radius in meters.
#   T_nebula           Nebula/circumplanetary disk temperature in Kelvin, used for the surface temperature, from Lunine and Stevenson (1982).
#   particle_radius_fn function(total_body_radius) returning one particle radius in meters for the next accretion step. Default is Type D (100 km embryos +- 50 %, appropriate for super-Earths). Other options:
#                         - Type A (fastest to run): runaway growth proportional to body radius: function(r) runif(1, 0.1*r, 0.5*r)
#                         - Type B (slow): Galilean-satellite-scale impactors (Barr & Canup 2008; Canup & Ward 2009): function(r) runif(1, 1, 1000)
#                         - Type C (very slow, best run on an HPC): dehydrated Europa-building pebbles (Ronnet et al. 2017): function(r) runif(1, 0.005, 0.5)
#   bootstrap_n        Number of full-body Monte Carlo realizations to run for statistics.
#   cores              Number of parallel workers to use.
#   out_file           Path to write a text summary of the result list. NULL (default) auto-names it from `body`; NA skips writing a file entirely.
#   seed               Whole number that makes a run repeatable: the same seed and arguments give the same result for any number of `cores`. NULL (default) gives a different result every run. Random numbers in the arguments themselves, such as runif() inside material_prob, are drawn in the calling session. Call set.seed() before AccretR() to make those repeatable as well.
#   material_prob_type "number" (default): material_prob is the fraction of particles made of each material, so dense materials supply more than that fraction of the mass. "mass": material_prob is the fraction of the accreted mass, averaged over many particles.
#   recipe             Name of a complete recipe in AccretR_recipes, such as "Europa2021". It replaces the defaults of the arguments it lists. An argument given in the call takes priority over the recipe. NULL (default) uses no recipe.
AccretR <- function(body = "OceanWorld",
                     material_list = list(list("Ice", Water_ice), list("CI", CI_composition)),
                     material_prob = c(0.5, 0.5),
                     seed_radius_m = 500,
                     T_nebula = 30,
                     particle_radius_fn = function(total_body_radius) runif(n = 1, min = 0.5, max = 1.5)*100000,
                     bootstrap_n = 100,
                     cores = max(1, parallel::detectCores() - 1),
                     out_file = NULL,
                     seed = NULL,
                     material_prob_type = "number",
                     recipe = NULL){

  # Take from the recipe every setting that is not given in the call.
  if (!is.null(recipe)) {
    if (!(is.character(recipe) && length(recipe) == 1 && recipe %in% names(AccretR_recipes))) {
      stop("Unknown recipe. Choose one of: ", paste(names(AccretR_recipes), collapse = ", "))
    }
    settings <- AccretR_recipes[[recipe]]
    for (name in setdiff(names(settings), names(match.call()))) assign(name, settings[[name]])
  }

  # Load the package to parallelize
  library(foreach)
  library(iterators)
  library(parallel)
  library(doParallel)
  library(plyr)
  library(ggplot2)
  library(scales)

  # Start the timer
  time_stamp <- proc.time()

  if (!body %in% names(AccretR_body_presets)) {
    stop("Unknown body '", body, "'. Choose one of: ", paste(names(AccretR_body_presets), collapse = ", "))
  }
  if (length(material_prob) != length(material_list)) {
    stop("material_prob must have the same length as material_list (", length(material_list), " entries).")
  }
  if (!(identical(material_prob_type, "number") || identical(material_prob_type, "mass"))) {
    stop("material_prob_type must be \"number\" or \"mass\".")
  }
  if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1 && is.finite(seed) && seed == round(seed) && abs(seed) <= .Machine$integer.max)) {
    stop("seed must be NULL or a single whole number.")
  }
  body_preset <- AccretR_body_presets[[body]]

  # Evaluate these arguments before touching the random number generator, so that an argument such as T_nebula = runif(1, 50, 150) draws from the user's own random numbers and not from those made for `seed`.
  force(seed_radius_m)
  force(T_nebula)
  force(particle_radius_fn)

  material_list <- AccretR_complete_materials(material_list)
  # An optional element is tracked if at least one material in the mix has a value for it. Otherwise its result is NA.
  optional_values <- vapply(material_list[material_prob > 0], function(material) material[[2]][16:19], numeric(4))
  tracked <- setNames(rowSums(!is.na(optional_values)) > 0, AccretR_optional_elements)

  particle_prob <- AccretR_particle_prob(material_list, material_prob, material_prob_type)

  # Whether the run succeeds, fails or is interrupted, put the session back as it was and stop the workers.
  restore_session <- AccretR_session_restorer()
  on.exit(restore_session(), add = TRUE)

  # Number of workers/cores used for parallelization.
  cl <- makeCluster(cores)
  on.exit(stopCluster(cl), add = TRUE, after = FALSE)
  registerDoParallel(cl)
  # Cluster workers start with empty environments, so the physical constants and
  # material compositions defined at the top of this script must be exported explicitly.
  clusterExport(cl, varlist = ls(envir = globalenv()), envir = globalenv())

  AccretR_main_subroutine <- function(){
    # Initial system values
    H_mass_kg <- 0
    C_mass_kg <- 0
    Mg_mass_kg <- 0
    Al_mass_kg <- 0
    Si_mass_kg <- 0
    S_mass_kg <- 0
    Ca_mass_kg <- 0
    Fe_mass_kg <- 0
    O_mass_kg <- 0
    Na_mass_kg <- 0
    K_mass_kg <- 0
    Cl_mass_kg <- 0
    N_mass_kg <- 0
    optional_mass_kg <- c(Ni = 0, Cr = 0, Mn = 0, P = 0)
    mass_without_value <- c(Ni = 0, Cr = 0, Mn = 0, P = 0) # Mass of the particles that have no value for the element, in kg
    total_body_mass <- 0
    N_particles <- 0
    E_accretion <- 0
    total_body_heat_capacity <- 0
    total_body_radius <- seed_radius_m #Start with a seed. For an icy moon, 10 m is appropriate. For a planet, <273 K temperatures are maintained until planet radius is = 500 m (Solomon 1979, Toksoz et al. 1978, Hanks & Anderson 1969, McSween et al. 2002).

    repeat{
      # Radius of the accreting particle, in meters.
      particle_radius <- particle_radius_fn(total_body_radius)

      # Volume of the accreting particle, in m^3.
      particle_volume <- 4/3*pi*(particle_radius^3)

	  #########################################

      # Select material class based on material_prob and material_prob_type. Normalization of the probabilities to 1 is done automatically by the "sample" function.
      select_material <- sample(material_list, 1, replace = TRUE, prob = particle_prob)

	    unlist_vector <- unlist(select_material)

	  #########################################

      # Obtain mass of the accreting particle, in kg, by multiplying particle volume by material class density:
      particle_mass <- (particle_volume)*(as.numeric(unlist_vector[[15]]))

      # Obtain total mass of elements:
      H_mass_kg <- H_mass_kg + (particle_mass*as.numeric(unlist_vector[[2]]))
      C_mass_kg <- C_mass_kg + (particle_mass*as.numeric(unlist_vector[[3]]))
      Mg_mass_kg <- Mg_mass_kg + (particle_mass*as.numeric(unlist_vector[[4]]))
      Al_mass_kg <- Al_mass_kg + (particle_mass*as.numeric(unlist_vector[[5]]))
      Si_mass_kg <- Si_mass_kg + (particle_mass*as.numeric(unlist_vector[[6]]))
      S_mass_kg <- S_mass_kg + (particle_mass*as.numeric(unlist_vector[[7]]))
      Ca_mass_kg <- Ca_mass_kg + (particle_mass*as.numeric(unlist_vector[[8]]))
      Fe_mass_kg <- Fe_mass_kg + (particle_mass*as.numeric(unlist_vector[[9]]))
      O_mass_kg <- O_mass_kg + (particle_mass*as.numeric(unlist_vector[[10]]))
      Na_mass_kg <- Na_mass_kg + (particle_mass*as.numeric(unlist_vector[[11]]))
      K_mass_kg <- K_mass_kg + (particle_mass*as.numeric(unlist_vector[[12]]))
      Cl_mass_kg <- Cl_mass_kg + (particle_mass*as.numeric(unlist_vector[[13]]))
      N_mass_kg <- N_mass_kg + (particle_mass*as.numeric(unlist_vector[[14]]))
      particle_optional <- as.numeric(unlist_vector[17:20])
      no_value <- is.na(particle_optional)
      optional_mass_kg[!no_value] <- optional_mass_kg[!no_value] + particle_mass*particle_optional[!no_value]
      mass_without_value[no_value] <- mass_without_value[no_value] + particle_mass

      # Normalize composition to 100 wt. %
      Sum_composition <- sum(H_mass_kg, C_mass_kg, Mg_mass_kg, Al_mass_kg, Si_mass_kg, S_mass_kg, Ca_mass_kg, Fe_mass_kg, O_mass_kg, Na_mass_kg, K_mass_kg, Cl_mass_kg, N_mass_kg, optional_mass_kg)
      H_wt_perc <- 100*H_mass_kg/Sum_composition
      C_wt_perc <- 100*C_mass_kg/Sum_composition
      Mg_wt_perc <- 100*Mg_mass_kg/Sum_composition
      Al_wt_perc <- 100*Al_mass_kg/Sum_composition
      Si_wt_perc <- 100*Si_mass_kg/Sum_composition
      S_wt_perc <- 100*S_mass_kg/Sum_composition
      Ca_wt_perc <- 100*Ca_mass_kg/Sum_composition
      Fe_wt_perc <- 100*Fe_mass_kg/Sum_composition
      O_wt_perc <- 100*O_mass_kg/Sum_composition
      Na_wt_perc <- 100*Na_mass_kg/Sum_composition
      K_wt_perc <- 100*K_mass_kg/Sum_composition
      Cl_wt_perc <- 100*Cl_mass_kg/Sum_composition
      N_wt_perc <- 100*N_mass_kg/Sum_composition

	  #########################################

      # Heat capacity equation (must come BEFORE mass, radius and growth track equations)
      particle_heat_capacity <- as.numeric(unlist_vector[[16]])
      total_body_heat_capacity <- (total_body_heat_capacity*total_body_mass + particle_heat_capacity*particle_mass)/(total_body_mass + particle_mass)

      # Calculate total body mass and radius according to the selected body's growth track (given in Earth radii and masses, from Sotin et al. 2007 (Icarus), modified to fit specific bodies).
      total_body_mass <- total_body_mass + particle_mass
      total_body_radius <- body_preset$growth_track(total_body_mass/Earth_mass_kg) * Earth_radius_m
      # Density of the body:
      total_body_bulk_density <- total_body_mass/(4/3*pi*(total_body_radius^3))

      # Energy equation (must come AFTER mass, radius and growth track equations).
      # E_accretion is the gravitational energy released by all impacts so far, in J: the sum of G*M*m/R over impacts of mass m. It is the discrete form of the heating term in Equation 1 of Bierson and Nimmo (2020), https://doi.org/10.3847/2041-8213/aba11a. It assumes impacts at escape velocity by particles much smaller than the body, and does not subtract radiation.
      E_accretion <- E_accretion + G*total_body_mass*particle_mass/total_body_radius

      # Total number of accreted particles
      N_particles=N_particles+1

      # Exit once the body has grown to the target radius for the selected body preset.
      if (total_body_radius>=body_preset$termination_radius_m) break
    }

    optional_wt_perc <- 100*optional_mass_kg/Sum_composition
    optional_wt_perc[!tracked] <- NA
    share_without_value <- 100*mass_without_value/total_body_mass

    # Surface temperature at the final radius, with the maximal water content. Bierson and Nimmo (2020), based on Kuramoto and Matsui (1994), give an alternative that includes radiation.
    water_mass_fraction <- AccretR_maximal_water(H_wt_perc, O_wt_perc)/100
    Temperature_LS1982 <- AccretR_surface_temperature(total_body_mass, total_body_radius, total_body_heat_capacity, water_mass_fraction, T_nebula)
    return(list("H wt. %" = H_wt_perc, "C wt. %" = C_wt_perc, "Mg wt. %" = Mg_wt_perc, "Al wt. %" = Al_wt_perc, "Si wt. %" = Si_wt_perc, "S wt. %" = S_wt_perc, "Ca wt. %" = Ca_wt_perc, "Fe wt. %" = Fe_wt_perc, "O wt. %" = O_wt_perc, "Na wt. %" = Na_wt_perc, "K wt. %" = K_wt_perc, "Cl wt. %" = Cl_wt_perc, "N wt. %" = N_wt_perc, "body radius (m)" = total_body_radius, "body mass (kg)" = total_body_mass, "body bulk density (kg/m^3)" = total_body_bulk_density, "Energy of accretion (J)" = E_accretion, "Surface temperature, upper limit without radiation (K)" = Temperature_LS1982, "Number of particles"=N_particles, "optional elements" = optional_wt_perc, "share without value" = share_without_value))
  }

  # Number of full bodies to build for statistics. Repeat the main subroutine bootstrap_n times and output all results into a transposed dataframe.
  body_streams <- if (is.null(seed)) NULL else AccretR_body_streams(seed, bootstrap_n)
  Total_bootstrap_run <- foreach(i=1:bootstrap_n) %dopar% {
    if (!is.null(body_streams)) assign(".Random.seed", body_streams[[i]], envir = globalenv())
    AccretR_main_subroutine()
  }
  # Ni, Cr, Mn and P, with one column per element and one row per body
  optional_wt_perc_all_runs <- do.call(rbind, lapply(Total_bootstrap_run, `[[`, "optional elements"))
  share_without_value_mean <- colMeans(do.call(rbind, lapply(Total_bootstrap_run, `[[`, "share without value")))
  Total_bootstrap_run <- lapply(Total_bootstrap_run, function(one_body) one_body[!names(one_body) %in% c("optional elements", "share without value")])
  Total_bootstrap_run_frame <- as.data.frame((Total_bootstrap_run))

  # Output medians and standard deviations of the data gathered in the data frame
  N_particles_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Number.of.particles", colnames(Total_bootstrap_run_frame))]))
  N_particles_median <- median(N_particles_all_runs)
  N_particles_mean <- mean(N_particles_all_runs)
  N_particles_sd <- sd(N_particles_all_runs)
  H_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("H.wt.", colnames(Total_bootstrap_run_frame))]))
  H_wt_perc_median <- median(H_wt_perc_all_runs)
  H_wt_perc_mean <- mean(H_wt_perc_all_runs)
  H_wt_perc_sd <- sd(H_wt_perc_all_runs)
  C_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("C.wt.", colnames(Total_bootstrap_run_frame))]))
  C_wt_perc_median <- median(C_wt_perc_all_runs)
  C_wt_perc_mean <- mean(C_wt_perc_all_runs)
  C_wt_perc_sd <- sd(C_wt_perc_all_runs)
  Mg_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Mg.wt.", colnames(Total_bootstrap_run_frame))]))
  Mg_wt_perc_median <- median(Mg_wt_perc_all_runs)
  Mg_wt_perc_mean <- mean(Mg_wt_perc_all_runs)
  Mg_wt_perc_sd <- sd(Mg_wt_perc_all_runs)
  Al_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Al.wt.", colnames(Total_bootstrap_run_frame))]))
  Al_wt_perc_median <- median(Al_wt_perc_all_runs)
  Al_wt_perc_mean <- mean(Al_wt_perc_all_runs)
  Al_wt_perc_sd <- sd(Al_wt_perc_all_runs)
  Si_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Si.wt.", colnames(Total_bootstrap_run_frame))]))
  Si_wt_perc_median <- median(Si_wt_perc_all_runs)
  Si_wt_perc_mean <- mean(Si_wt_perc_all_runs)
  Si_wt_perc_sd <- sd(Si_wt_perc_all_runs)
  S_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("S.wt.", colnames(Total_bootstrap_run_frame))]))
  S_wt_perc_median <- median(S_wt_perc_all_runs)
  S_wt_perc_mean <- mean(S_wt_perc_all_runs)
  S_wt_perc_sd <- sd(S_wt_perc_all_runs)
  Ca_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Ca.wt.", colnames(Total_bootstrap_run_frame))]))
  Ca_wt_perc_median <- median(Ca_wt_perc_all_runs)
  Ca_wt_perc_mean <- mean(Ca_wt_perc_all_runs)
  Ca_wt_perc_sd <- sd(Ca_wt_perc_all_runs)
  Fe_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Fe.wt.", colnames(Total_bootstrap_run_frame))]))
  Fe_wt_perc_median <- median(Fe_wt_perc_all_runs)
  Fe_wt_perc_mean <- mean(Fe_wt_perc_all_runs)
  Fe_wt_perc_sd <- sd(Fe_wt_perc_all_runs)
  O_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("O.wt.", colnames(Total_bootstrap_run_frame))]))
  O_wt_perc_median <- median(O_wt_perc_all_runs)
  O_wt_perc_mean <- mean(O_wt_perc_all_runs)
  O_wt_perc_sd <- sd(O_wt_perc_all_runs)
  Na_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Na.wt.", colnames(Total_bootstrap_run_frame))]))
  Na_wt_perc_median <- median(Na_wt_perc_all_runs)
  Na_wt_perc_mean <- mean(Na_wt_perc_all_runs)
  Na_wt_perc_sd <- sd(Na_wt_perc_all_runs)
  K_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("K.wt.", colnames(Total_bootstrap_run_frame))]))
  K_wt_perc_median <- median(K_wt_perc_all_runs)
  K_wt_perc_mean <- mean(K_wt_perc_all_runs)
  K_wt_perc_sd <- sd(K_wt_perc_all_runs)
  Cl_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Cl.wt.", colnames(Total_bootstrap_run_frame))]))
  Cl_wt_perc_median <- median(Cl_wt_perc_all_runs)
  Cl_wt_perc_mean <- mean(Cl_wt_perc_all_runs)
  Cl_wt_perc_sd <- sd(Cl_wt_perc_all_runs)
  N_wt_perc_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("N.wt.", colnames(Total_bootstrap_run_frame))]))
  N_wt_perc_median <- median(N_wt_perc_all_runs)
  N_wt_perc_mean <- mean(N_wt_perc_all_runs)
  N_wt_perc_sd <- sd(N_wt_perc_all_runs)
  Total_body_radius_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("body.radius", colnames(Total_bootstrap_run_frame))]))
  Total_body_radius_median <- median(Total_body_radius_all_runs)
  Total_body_radius_mean <- mean(Total_body_radius_all_runs)
  Total_body_radius_sd <- sd(Total_body_radius_all_runs)
  Total_body_density_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("body.bulk.density", colnames(Total_bootstrap_run_frame))]))
  Total_body_density_median <- median(Total_body_density_all_runs)
  Total_body_density_mean <- mean(Total_body_density_all_runs)
  Total_body_density_sd <- sd(Total_body_density_all_runs)
  Total_body_mass_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("body.mass", colnames(Total_bootstrap_run_frame))]))
  Total_body_mass_median <- median(Total_body_mass_all_runs)
  Total_body_mass_mean <- mean(Total_body_mass_all_runs)
  Total_body_mass_sd <- sd(Total_body_mass_all_runs)
  Accretion_energy_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Energy.of.accretion", colnames(Total_bootstrap_run_frame))]))
  Accretion_energy_median <- median(Accretion_energy_all_runs)
  Accretion_energy_mean <- mean(Accretion_energy_all_runs)
  Accretion_energy_sd <- sd(Accretion_energy_all_runs)
  Temperature_LS1982_all_runs <- as.numeric(unlist(Total_bootstrap_run_frame[, grep("Surface.temperature", colnames(Total_bootstrap_run_frame))]))
  Temperature_LS1982_median <- median(Temperature_LS1982_all_runs)
  Temperature_LS1982_mean <- mean(Temperature_LS1982_all_runs)
  Temperature_LS1982_sd <- sd(Temperature_LS1982_all_runs)
  # Maximal water of each body, limited by its hydrogen or oxygen
  Max_water_wt_perc_all_runs <- AccretR_maximal_water(H_wt_perc_all_runs, O_wt_perc_all_runs)
  Max_water_wt_perc_median <- median(Max_water_wt_perc_all_runs)
  Max_water_wt_perc_mean <- mean(Max_water_wt_perc_all_runs)
  Max_water_wt_perc_sd <- sd(Max_water_wt_perc_all_runs)

  # Output the type of parallelization used, and the number of workers
  Workers_used <- c(getDoParName(), getDoParWorkers())

  # Plot histograms

  # Multiple plot function from http://www.cookbook-r.com/Graphs/Multiple_graphs_on_one_page_(ggplot2)/
  #
  # ggplot objects can be passed in ..., or to plotlist (as a list of ggplot objects)
  # - cols:   Number of columns in layout
  # - layout: A matrix specifying the layout. If present, 'cols' is ignored.
  #
  # If the layout is something like matrix(c(1,2,3,3), nrow=2, byrow=TRUE),
  # then plot 1 will go in the upper left, 2 will go in the upper right, and
  # 3 will go all the way across the bottom.
  #
  multiplot <- function(..., plotlist=NULL, file, cols=1, layout=NULL) {
    library(grid)

    # Make a list from the ... arguments and plotlist
    plots <- c(list(...), plotlist)

    numPlots = length(plots)

    # If layout is NULL, then use 'cols' to determine layout
    if (is.null(layout)) {
      # Make the panel
      # ncol: Number of columns of plots
      # nrow: Number of rows needed, calculated from # of cols
      layout <- matrix(seq(1, cols * ceiling(numPlots/cols)),
                       ncol = cols, nrow = ceiling(numPlots/cols))
    }

    if (numPlots==1) {
      print(plots[[1]])
      return(invisible(plots[[1]]))

    } else {
      # Set up the page
      grid.newpage()
      pushViewport(viewport(layout = grid.layout(nrow(layout), ncol(layout))))

      # Make each plot, in the correct location
      for (i in 1:numPlots) {
        # Get the i,j matrix positions of the regions that contain this subplot
        matchidx <- as.data.frame(which(layout == i, arr.ind = TRUE))

        print(plots[[i]], vp = viewport(layout.pos.row = matchidx$row,
                                        layout.pos.col = matchidx$col))
      }

      # Capture the assembled page as a grob so it can be reprinted or saved
      # (e.g. via ggsave) after this function returns, instead of being lost
      # as soon as the graphics device closes.
      return(invisible(grid.grab(wrap.grobs = TRUE)))
    }
  }

  # AccretR histogram plots sensu strictu
  N_particles_all_runs_frame <- ldply(N_particles_all_runs, data.frame)
  N_particles_all_runs_plot <<- ggplot(N_particles_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    scale_x_continuous(labels = scientific) +
    xlab("Number of accreting planetesimals") +
    theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Total_body_radius_all_runs_frame <- ldply(Total_body_radius_all_runs, data.frame)
  Total_body_radius_all_runs_plot <<- ggplot(Total_body_radius_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    scale_x_continuous(labels = scientific) + xlab("Total body radius (m)") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Total_body_mass_all_runs_frame <- ldply(Total_body_mass_all_runs, data.frame)
  Total_body_mass_all_runs_plot <<- ggplot(Total_body_mass_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    scale_x_continuous(labels = scientific) + xlab("Total body mass (kg)") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Total_body_density_all_runs_frame <- ldply(Total_body_density_all_runs, data.frame)
  Total_body_density_all_runs_plot <<- ggplot(Total_body_density_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab((expression(paste("Bulk body densities (",kg/m^3,")")))) + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Accretion_energy_all_runs_frame <- ldply(Accretion_energy_all_runs, data.frame)
  Accretion_energy_all_runs_plot <<- ggplot(Accretion_energy_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    scale_x_continuous(labels = scientific) + xlab("Accretion energies (J)") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Temperature_LS1982_all_runs_frame <- ldply(Temperature_LS1982_all_runs, data.frame)
  Temperature_LS1982_all_runs_plot <<- ggplot(Temperature_LS1982_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    scale_x_continuous(labels = scientific) +
    xlab("Surface temperature, upper limit without radiation (K)") +
    theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  AccretR_body_result_plot <<- multiplot(N_particles_all_runs_plot, Total_body_radius_all_runs_plot, Total_body_mass_all_runs_plot, Total_body_density_all_runs_plot, Accretion_energy_all_runs_plot, Temperature_LS1982_all_runs_plot, cols=2)
  ggsave("AccretR_body_result_plot.png", plot = AccretR_body_result_plot, width = 10, height = 12, dpi = 300)

  H_wt_perc_all_runs_frame <- ldply(H_wt_perc_all_runs, data.frame)
  H_wt_perc_all_runs_plot <<- ggplot(H_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk H wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  C_wt_perc_all_runs_frame <- ldply(C_wt_perc_all_runs, data.frame)
  C_wt_perc_all_runs_plot <<- ggplot(C_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk C wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Mg_wt_perc_all_runs_frame <- ldply(Mg_wt_perc_all_runs, data.frame)
  Mg_wt_perc_all_runs_plot <<- ggplot(Mg_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Mg wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Al_wt_perc_all_runs_frame <- ldply(Al_wt_perc_all_runs, data.frame)
  Al_wt_perc_all_runs_plot <<- ggplot(Al_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Al wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Si_wt_perc_all_runs_frame <- ldply(Si_wt_perc_all_runs, data.frame)
  Si_wt_perc_all_runs_plot <<- ggplot(Si_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Si wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  S_wt_perc_all_runs_frame <- ldply(S_wt_perc_all_runs, data.frame)
  S_wt_perc_all_runs_plot <<- ggplot(S_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk S wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Ca_wt_perc_all_runs_frame <- ldply(Ca_wt_perc_all_runs, data.frame)
  Ca_wt_perc_all_runs_plot <<- ggplot(Ca_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Ca wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Fe_wt_perc_all_runs_frame <- ldply(Fe_wt_perc_all_runs, data.frame)
  Fe_wt_perc_all_runs_plot <<- ggplot(Fe_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Fe wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  O_wt_perc_all_runs_frame <- ldply(O_wt_perc_all_runs, data.frame)
  O_wt_perc_all_runs_plot <<- ggplot(O_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk O wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Na_wt_perc_all_runs_frame <- ldply(Na_wt_perc_all_runs, data.frame)
  Na_wt_perc_all_runs_plot <<- ggplot(Na_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Na wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  K_wt_perc_all_runs_frame <- ldply(K_wt_perc_all_runs, data.frame)
  K_wt_perc_all_runs_plot <<- ggplot(K_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk K wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  Cl_wt_perc_all_runs_frame <- ldply(Cl_wt_perc_all_runs, data.frame)
  Cl_wt_perc_all_runs_plot <<- ggplot(Cl_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk Cl wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  N_wt_perc_all_runs_frame <- ldply(N_wt_perc_all_runs, data.frame)
  N_wt_perc_all_runs_plot <<- ggplot(N_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab("Bulk N wt. %") + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  # Ni, Cr, Mn and P have a histogram only if a material in the mix has a value for them.
  optional_plots <- lapply(AccretR_optional_elements[tracked], function(element) {
    ggplot(data.frame(wt_perc = optional_wt_perc_all_runs[, element]), aes(x=wt_perc)) +
      geom_histogram(bins = 15) +
      geom_vline(aes(xintercept=median(wt_perc)), color="red", linetype="dashed") +
      geom_vline(aes(xintercept=mean(wt_perc)), color="blue", linetype="dotdash") +
      xlab(paste("Bulk", element, "wt. %")) + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")
  })

  Max_water_wt_perc_all_runs_frame <- ldply(Max_water_wt_perc_all_runs, data.frame)
  Max_water_wt_perc_all_runs_plot <<- ggplot(Max_water_wt_perc_all_runs_frame, aes(x=X..i..)) +
    geom_histogram(bins = 15) +  geom_vline(aes(xintercept=median(X..i..)), color="red", linetype="dashed") +
    geom_vline(aes(xintercept=mean(X..i..)), color="blue", linetype="dotdash") +
    xlab((expression(paste("Maximal ", H[2],"O wt. %")))) + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean")

  AccretR_composition_result_plot <<- multiplot(H_wt_perc_all_runs_plot, C_wt_perc_all_runs_plot, Mg_wt_perc_all_runs_plot, Al_wt_perc_all_runs_plot, Si_wt_perc_all_runs_plot, S_wt_perc_all_runs_plot, Ca_wt_perc_all_runs_plot, Fe_wt_perc_all_runs_plot, O_wt_perc_all_runs_plot, Na_wt_perc_all_runs_plot, K_wt_perc_all_runs_plot, Cl_wt_perc_all_runs_plot, N_wt_perc_all_runs_plot,Max_water_wt_perc_all_runs_plot, plotlist = optional_plots, cols=3)
  ggsave("AccretR_composition_result_plot.png", plot = AccretR_composition_result_plot, width = 14, height = 16, dpi = 300)

  # Results for Ni, Cr, Mn and P
  optional_results <- list()
  for (element in AccretR_optional_elements) {
    wt_perc <- optional_wt_perc_all_runs[, element]
    optional_results[paste(c("Median", "Mean", "Standard deviation"), element, "wt. %")] <- list(median(wt_perc), mean(wt_perc), sd(wt_perc))
  }
  optional_results[paste("Mean mass share without", AccretR_optional_elements, "value (%)")] <- as.list(unname(share_without_value_mean))

  # Return results
  AccretR_result <<- c(list("Median H wt. %" = H_wt_perc_median, "Mean H wt. %" = H_wt_perc_mean, "Standard deviation H wt. %" = H_wt_perc_sd, "Median C wt. %" = C_wt_perc_median, "Mean C wt. %" = C_wt_perc_mean, "Standard deviation C wt. %" = C_wt_perc_sd, "Median Mg wt. %" = Mg_wt_perc_median, "Mean Mg wt. %" = Mg_wt_perc_mean, "Standard deviation Mg wt. %" = Mg_wt_perc_sd, "Median Al wt. %" = Al_wt_perc_median, "Mean Al wt. %" = Al_wt_perc_mean, "Standard deviation Al wt. %" = Al_wt_perc_sd, "Median Si wt. %" = Si_wt_perc_median, "Mean Si wt. %" = Si_wt_perc_mean, "Standard deviation Si wt. %" = Si_wt_perc_sd, "Median S wt. %" = S_wt_perc_median, "Mean S wt. %" = S_wt_perc_mean, "Standard deviation S wt. %" = S_wt_perc_sd, "Median Ca wt. %" = Ca_wt_perc_median, "Mean Ca wt. %" = Ca_wt_perc_mean, "Standard deviation Ca wt. %" = Ca_wt_perc_sd, "Median Fe wt. %" = Fe_wt_perc_median, "Mean Fe wt. %" = Fe_wt_perc_mean, "Standard deviation Fe wt. %" = Fe_wt_perc_sd, "Median O wt. %" = O_wt_perc_median, "Mean O wt. %" = O_wt_perc_mean, "Standard deviation O wt. %" = O_wt_perc_sd, "Median Na wt. %" = Na_wt_perc_median, "Mean Na wt. %" = Na_wt_perc_mean, "Standard deviation Na wt. %" = Na_wt_perc_sd, "Median K wt. %" = K_wt_perc_median, "Mean K wt. %" = K_wt_perc_mean, "Standard deviation K wt. %" = K_wt_perc_sd, "Median Cl wt. %" = Cl_wt_perc_median, "Mean Cl wt. %" = Cl_wt_perc_mean, "Standard deviation Cl wt. %" = Cl_wt_perc_sd, "Median N wt. %" = N_wt_perc_median, "Mean N wt. %" = N_wt_perc_mean, "Standard deviation N wt. %" = N_wt_perc_sd), optional_results,
                       list("Median maximum H2O wt. %" = Max_water_wt_perc_median, "Mean maximum H2O wt. %" = Max_water_wt_perc_mean, "Standard deviation maximum H2O wt. %" = Max_water_wt_perc_sd, "Median number of particles" = N_particles_median, "Mean number of particles" = N_particles_mean, "Standard deviation number of particles" = N_particles_sd, "Median total body radius (m)" = Total_body_radius_median, "Mean total body radius (m)" = Total_body_radius_mean, "Standard deviation total body radius (m)" = Total_body_radius_sd, "Median total body mass (kg)" = Total_body_mass_median, "Mean total body mass (kg)" = Total_body_mass_mean, "Standard deviation total body mass (kg)" = Total_body_mass_sd, "Median body bulk density" = Total_body_density_median, "Mean body bulk density" = Total_body_density_mean, "Standard deviation body bulk density" = Total_body_density_sd, "Median accretion energy (J)" = Accretion_energy_median, "Mean accretion energy (J)" = Accretion_energy_mean, "Standard deviation accretion energy (J)" = Accretion_energy_sd, "Median surface temperature, upper limit without radiation (K)" = Temperature_LS1982_median, "Mean surface temperature, upper limit without radiation (K)" = Temperature_LS1982_mean, "Standard deviation surface temperature, upper limit without radiation (K)" = Temperature_LS1982_sd, "Workers used" = Workers_used, "Elapsed time" = proc.time()-time_stamp))

  # Write the results to the output file (auto-named from `body` unless out_file is given; pass out_file = NA to skip writing a file). The print out sink is freed on exit.
  if (is.null(out_file)) out_file <- paste0("AccretR_output_", body, ".txt")
  if (!identical(out_file, NA)) {
    sink(out_file)
    on.exit(sink(), add = TRUE, after = FALSE)
    print(AccretR_result)
  }

  missing_values <- AccretR_missing_value_warning(material_list, material_prob, share_without_value_mean, tracked)
  if (!is.null(missing_values)) warning(missing_values, call. = FALSE)

  return(AccretR_result)
}
