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

# Median, mean and standard deviation of each column of all_runs, which has one row per body. The names of the result start with the statistic, such as "Median H wt. %". With percentiles = TRUE, the result also has the two limits that contain the middle 95% of the bodies.
AccretR_statistics <- function(all_runs, percentiles = FALSE){
  statistics <- list("Median" = median, "Mean" = mean, "Standard deviation" = sd)
  if (percentiles) {
    percentile <- function(probability) function(values) if (anyNA(values)) NA_real_ else quantile(values, probability, names = FALSE)
    statistics <- c(statistics, list("2.5th percentile" = percentile(0.025), "97.5th percentile" = percentile(0.975)))
  }
  results <- list()
  for (quantity in colnames(all_runs)) {
    results[paste(names(statistics), quantity)] <- lapply(statistics, function(statistic) statistic(all_runs[, quantity]))
  }
  results
}

#' Build a moon or planet from meteorites, comets and ice
#'
#' Accretes a body one particle at a time from a mix of materials, and repeats this for many bodies. The result gives the bulk composition, the maximal water content, the energy released by impacts and an upper limit for the surface temperature, with the variation between bodies.
#'
#' @param body Name of the body to build, which sets its growth track and final radius: `"Europa"`, `"Titan"`, `"Enceladus"`, `"Ceres"`, `"OceanWorld"` or `"TelluricWorld"`. [AccretR_body_presets] has the values.
#' @param material_list List of the materials to accrete, each as `list(name, composition)`. The composition is one of the [materials] of the package, such as `CI_composition`, or a vector of 15 numbers (H, C, Mg, Al, Si, S, Ca, Fe, O, Na, K, Cl and N in wt. %, density in kg/m^3 and heat capacity in J/(kg K)), or 19 with Ni, Cr, Mn and P in wt. % last. `NA` marks a missing value of the last four.
#' @param material_prob Fraction of each material in `material_list`, in the same order. The fractions need not add up to 1. A function without arguments that returns such fractions gives every body its own mix. [material_mixes] has three functions of this kind, and the result then also has the 2.5th and 97.5th percentiles of each quantity.
#' @param seed_radius_m Radius in meters of the body at the start.
#' @param T_nebula Temperature in kelvin of the nebula or circumplanetary disk, used for the surface temperature.
#' @param particle_radius_fn `function(total_body_radius, n)` that returns the radii of the next `n` particles in meters. A function without the argument `n` must return one radius, and is slower for small particles. See the section on particle size.
#' @param bootstrap_n Number of separate bodies to build.
#' @param cores Number of parallel workers. The default is one fewer than the number of cores.
#' @param out_file File for a text summary of the result. `NULL` names the file from `body`, and `NA` writes no file.
#' @param seed Whole number that makes a run repeatable, for any number of `cores`. `NULL` gives a different result every run. It also applies to the functions given as `particle_radius_fn` and `material_prob`. Random numbers in the arguments themselves, such as `material_prob = runif(2)`, are drawn in the calling session. Call `set.seed()` before `AccretR()` to make those repeatable as well.
#' @param material_prob_type `"number"`: `material_prob` is the fraction of particles made of each material, so dense materials supply more than that fraction of the mass. `"mass"`: `material_prob` is the fraction of the accreted mass, averaged over many particles.
#' @param recipe Name of a published recipe in [AccretR_recipes], such as `"Europa2021"`. It replaces the defaults of the arguments it lists. An argument given in the call takes priority over the recipe.
#' @param vary_hydrogen `TRUE` draws the hydrogen of the materials for every body from its uncertainty, as described in [hydrogen_uncertainty]. The result then also has the 2.5th and 97.5th percentiles of each quantity. `FALSE` uses the same compositions in every body.
#'
#' @section Particle size:
#' Large particles make the composition vary more between bodies, because fewer of them make up a body. These functions give the sizes proposed for different settings:
#'
#' - Type A, runaway growth in proportion to the radius of the body (fastest): `function(r, n) runif(n, 0.1*r, 0.5*r)`
#' - Type B, impactors on Jupiter's large moons (Barr and Canup 2008; Canup and Ward 2009), about 45 minutes for each Europa: `function(r, n) runif(n, 1, 1000)`
#' - Type C, dehydrated pebbles that build Europa (Ronnet et al. 2017), not feasible because a Europa needs about 1e20 particles: `function(r, n) runif(n, 0.005, 0.5)`
#' - Type D, embryos of 50 to 150 km, appropriate for super-Earths (default): `function(r, n) runif(n, 0.5, 1.5)*100000`
#'
#' @section Limits of the results:
#' The maximal water content is the water that would form if all the hydrogen of the body combined with its oxygen. A real body has less, because some hydrogen and oxygen stay in rock and organic matter.
#'
#' The surface temperature follows Equation 25 of Lunine and Stevenson (1982), <https://doi.org/10.1016/0019-1035(82)90166-X>. It is not realistic, above all for the super-Earths, because the equation includes no radiation and no melting or vaporization of rock.
#'
#' The standard deviations describe the variation between bodies. With fixed fractions in `material_prob`, this variation comes only from the number and size of the particles. `vary_hydrogen = TRUE` adds the uncertainty of the hydrogen in the materials. The uncertainty of the other elements is not included.
#'
#' @return A named list with the median, mean and standard deviation over all bodies of each quantity: elements and maximal water in wt. %, number of particles, radius, mass, density, accretion energy and surface temperature. It also has the mean share of the mass without a value for Ni, Cr, Mn and P, the type and number of workers, and the elapsed time. Print `names()` of the result to see all of them.
#'
#' The function also saves two figures in the working directory, `AccretR_body_result_plot.png` and `AccretR_composition_result_plot.png`. It keeps the result, both figures and their histograms in the workspace, as `AccretR_result`, `AccretR_body_result_plot`, `H_wt_perc_all_runs_plot` and so on, where they replace objects with the same names.
#'
#' @references
#' Melwani Daswani et al. (2021), <https://doi.org/10.1029/2021GL094143>.
#'
#' @examples
#' # The figures are saved in the working directory.
#' old_dir <- setwd(tempdir())
#'
#' # Europa as in Melwani Daswani et al. (2021)
#' result <- AccretR(recipe = "Europa2021", bootstrap_n = 300, seed = 2021, cores = 2)
#' result[["Mean maximum H2O wt. %"]]               # 3.548417
#' result[["Standard deviation maximum H2O wt. %"]] # 0.6204861
#'
#' # Enceladus from equal masses of ice and CM chondrite
#' result <- AccretR(body = "Enceladus",
#'                   material_list = list(list("Ice", Water_ice), list("CM", CM_composition)),
#'                   material_prob = c(0.5, 0.5), material_prob_type = "mass",
#'                   particle_radius_fn = function(r, n) runif(n, 0.1*r, 0.5*r),
#'                   bootstrap_n = 10, cores = 2)
#'
#' setwd(old_dir)
#' @include constants.R materials.R bodies-and-recipes.R
#' @importFrom ggplot2 .data aes geom_histogram geom_vline ggplot ggsave labs margin scale_x_continuous theme theme_bw xlab
#' @importFrom grid grid.grab grid.layout grid.newpage pushViewport viewport
#' @importFrom parallel clusterCall clusterExport makeCluster parLapply stopCluster
#' @importFrom stats median quantile rexp rnorm runif sd setNames
#' @importFrom utils read.csv
#' @export
AccretR <- function(body = "OceanWorld",
                     material_list = list(list("Ice", Water_ice), list("CI", CI_composition)),
                     material_prob = c(0.5, 0.5),
                     seed_radius_m = 500,
                     T_nebula = 30,
                     particle_radius_fn = function(total_body_radius, n) runif(n, min = 0.5, max = 1.5)*100000,
                     bootstrap_n = 100,
                     cores = max(1, parallel::detectCores() - 1),
                     out_file = NULL,
                     seed = NULL,
                     material_prob_type = "number",
                     recipe = NULL,
                     vary_hydrogen = FALSE){

  # Take from the recipe every setting that is not given in the call.
  if (!is.null(recipe)) {
    if (!(is.character(recipe) && length(recipe) == 1 && recipe %in% names(AccretR_recipes))) {
      stop("Unknown recipe. Choose one of: ", paste(names(AccretR_recipes), collapse = ", "))
    }
    settings <- AccretR_recipes[[recipe]]
    for (name in setdiff(names(settings), names(match.call()))) assign(name, settings[[name]])
  }

  # Start the timer
  time_stamp <- proc.time()

  if (!body %in% names(AccretR_body_presets)) {
    stop("Unknown body '", body, "'. Choose one of: ", paste(names(AccretR_body_presets), collapse = ", "))
  }
  mix_varies <- is.function(material_prob)
  if (!mix_varies) AccretR_check_fractions(material_prob, length(material_list))
  if (!(identical(material_prob_type, "number") || identical(material_prob_type, "mass"))) {
    stop("material_prob_type must be \"number\" or \"mass\".")
  }
  if (inherits(material_prob, "AccretR_mass_fractions") && material_prob_type != "mass") {
    stop("AccretR_any_mix() and AccretR_supply_delivery() give fractions of the mass, so material_prob needs material_prob_type = \"mass\".")
  }
  if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1 && is.finite(seed) && seed == round(seed) && abs(seed) <= .Machine$integer.max)) {
    stop("seed must be NULL or a single whole number.")
  }
  if (!(isTRUE(vary_hydrogen) || isFALSE(vary_hydrogen))) stop("vary_hydrogen must be TRUE or FALSE.")
  body_preset <- AccretR_body_presets[[body]]

  # Evaluate these arguments before touching the random number generator, so that an argument such as T_nebula = runif(1, 50, 150) draws from the user's own random numbers and not from those made for `seed`.
  force(seed_radius_m)
  force(T_nebula)
  force(particle_radius_fn)

  material_entries <- material_list
  material_list <- AccretR_complete_materials(material_entries)
  hydrogen <- if (vary_hydrogen) AccretR_hydrogen_uncertainties(material_entries, material_list) else NULL
  if (vary_hydrogen && any(lengths(hydrogen) == 0)) {
    message("The hydrogen of these materials stays fixed, because they have no uncertainty: ", paste(vapply(material_list[lengths(hydrogen) == 0], `[[`, character(1), 1), collapse = ", "))
  }
  # Concentration of each element (row) in each material (column), in wt. %. A missing value counts as zero, and the mass without a value is added up separately.
  composition <- vapply(material_list, function(material) material[[2]][AccretR_elements], numeric(length(AccretR_elements)))
  no_value <- is.na(composition)
  composition[no_value] <- 0
  density <- vapply(material_list, function(material) material[[2]][["density"]], numeric(1)) # kg/m^3
  heat_capacity <- vapply(material_list, function(material) material[[2]][["heat_capacity"]], numeric(1)) # J/(kg K)

  # Whether the run succeeds, fails or is interrupted, put the session back as it was and stop the workers.
  restore_session <- AccretR_session_restorer()
  on.exit(restore_session(), add = TRUE)

  # Number of workers/cores used for parallelization.
  cl <- makeCluster(cores)
  on.exit(stopCluster(cl), add = TRUE, after = FALSE)
  # The workers load the installed package, so they need the library that it is in.
  clusterCall(cl, eval, call(".libPaths", c(dirname(getNamespaceInfo("AccretR", "path")), .libPaths())), envir = globalenv())
  # particle_radius_fn and material_prob may use objects from the user's workspace.
  clusterExport(cl, varlist = ls(envir = globalenv()), envir = globalenv())

  AccretR_main_subroutine <- function(){
    # A function draws the fractions of this body from its own random number stream, before its first particle.
    fractions <- if (mix_varies) AccretR_check_fractions(material_prob(), length(material_list)) else material_prob
    particle_prob <- AccretR_particle_prob(material_list, fractions, material_prob_type)
    accreted <- AccretR_accrete(body_preset, seed_radius_m, particle_radius_fn, particle_prob, density)
    # The hydrogen is drawn after the last particle, so a run with the same seed has the same particles with and without vary_hydrogen.
    if (vary_hydrogen) composition <- AccretR_vary_hydrogen(composition, hydrogen)
    element_mass_kg <- drop(composition %*% accreted$mass_by_material)
    share_without_value <- 100*drop(no_value %*% accreted$mass_by_material)/accreted$mass
    total_body_heat_capacity <- sum(heat_capacity*accreted$mass_by_material)/accreted$mass
    total_body_bulk_density <- accreted$mass/(4/3*pi*accreted$radius^3)

    # Normalize composition to 100 wt. %
    wt_perc <- 100*element_mass_kg/sum(element_mass_kg)
    maximal_water <- AccretR_maximal_water(wt_perc[["H"]], wt_perc[["O"]])

    # Surface temperature at the final radius, with the maximal water content. Bierson and Nimmo (2020), based on Kuramoto and Matsui (1994), give an alternative that includes radiation.
    Temperature_LS1982 <- AccretR_surface_temperature(accreted$mass, accreted$radius, total_body_heat_capacity, maximal_water/100, T_nebula)
    results <- c(wt_perc, maximal_water, accreted$N_particles, accreted$radius, accreted$mass, total_body_bulk_density, accreted$E_accretion, Temperature_LS1982)
    names(results) <- c(paste(AccretR_elements, "wt. %"), "maximum H2O wt. %", "number of particles", "total body radius (m)", "total body mass (kg)", "body bulk density",
                        "accretion energy (J)", "surface temperature, upper limit without radiation (K)")
    list(results = results, share_without_value = share_without_value, in_mix = fractions > 0)
  }

  # Number of full bodies to build for statistics. Repeat the main subroutine bootstrap_n times and put the results in a matrix with one row per body.
  body_streams <- if (is.null(seed)) NULL else AccretR_body_streams(seed, bootstrap_n)
  Total_bootstrap_run <- parLapply(cl, seq_len(bootstrap_n), function(i) {
    if (!is.null(body_streams)) assign(".Random.seed", body_streams[[i]], envir = globalenv())
    AccretR_main_subroutine()
  })
  all_runs <- do.call(rbind, lapply(Total_bootstrap_run, `[[`, "results"))
  share_without_value_mean <- colMeans(do.call(rbind, lapply(Total_bootstrap_run, `[[`, "share_without_value")))[AccretR_optional_elements]

  # Materials that are in the mix of at least one body. An element is tracked if at least one of them has a value for it. Otherwise its result is NA.
  in_mix <- Reduce(`|`, lapply(Total_bootstrap_run, `[[`, "in_mix"))
  tracked <- rowSums(!no_value[, in_mix, drop = FALSE]) > 0
  all_runs[, paste(AccretR_elements, "wt. %")[!tracked]] <- NA

  # Output the type of parallelization used, and the number of workers
  Workers_used <- c(class(cl)[1], length(cl))

  # AccretR histogram plots sensu strictu. An element has a histogram only if a material in the mix has a value for it.
  body_plots <- list(
    N_particles = AccretR_histogram(all_runs[, "number of particles"], "Number of accreting planetesimals"),
    Total_body_radius = AccretR_histogram(all_runs[, "total body radius (m)"], "Total body radius (m)"),
    Total_body_mass = AccretR_histogram(all_runs[, "total body mass (kg)"], "Total body mass (kg)"),
    Total_body_density = AccretR_histogram(all_runs[, "body bulk density"], expression(paste("Bulk body densities (",kg/m^3,")"))),
    Accretion_energy = AccretR_histogram(all_runs[, "accretion energy (J)"], "Accretion energies (J)"),
    Temperature_LS1982 = AccretR_histogram(all_runs[, "surface temperature, upper limit without radiation (K)"], "Surface temperature, upper limit without radiation (K)")
  )
  element_plots <- lapply(setNames(nm = AccretR_elements[tracked]), function(element) AccretR_histogram(all_runs[, paste(element, "wt. %")], paste("Bulk", element, "wt. %")))
  main_plots <- setNames(element_plots[AccretR_main_elements], paste0(AccretR_main_elements, "_wt_perc"))
  water_plot <- list(Max_water_wt_perc = AccretR_histogram(all_runs[, "maximum H2O wt. %"], expression(paste("Maximal ", H[2],"O wt. %"))))

  body_figure <- AccretR_multiplot(plotlist = body_plots, cols=2)
  ggsave("AccretR_body_result_plot.png", plot = body_figure, width = 10, height = 12, dpi = 300)

  optional_plots <- element_plots[setdiff(names(element_plots), AccretR_main_elements)]
  composition_figure <- AccretR_multiplot(plotlist = c(main_plots, water_plot, optional_plots), cols=3)
  ggsave("AccretR_composition_result_plot.png", plot = composition_figure, width = 14, height = 16, dpi = 300)

  # Return results
  element_columns <- seq_along(AccretR_elements)
  missing_shares <- as.list(setNames(share_without_value_mean, paste("Mean mass share without", AccretR_optional_elements, "value (%)")))
  AccretR_result <- c(AccretR_statistics(all_runs[, element_columns, drop = FALSE], mix_varies || vary_hydrogen), missing_shares, AccretR_statistics(all_runs[, -element_columns, drop = FALSE], mix_varies || vary_hydrogen),
                       list("Workers used" = Workers_used, "Elapsed time" = proc.time()-time_stamp))

  # Keep the result, both figures and the histograms (as H_wt_perc_all_runs_plot and so on) in the user's workspace.
  histograms <- c(body_plots, main_plots, water_plot)
  names(histograms) <- paste0(names(histograms), "_all_runs_plot")
  workspace <- c(list(AccretR_result = AccretR_result, AccretR_body_result_plot = body_figure, AccretR_composition_result_plot = composition_figure), histograms)
  list2env(workspace, envir = globalenv())

  # Write the results to the output file (auto-named from `body` unless out_file is given; pass out_file = NA to skip writing a file). The print out sink is freed on exit.
  if (is.null(out_file)) out_file <- paste0("AccretR_output_", body, ".txt")
  if (!identical(out_file, NA)) {
    sink(out_file)
    on.exit(sink(), add = TRUE, after = FALSE)
    print(AccretR_result)
  }

  missing_values <- AccretR_missing_value_warning(material_list, in_mix, share_without_value_mean, tracked[AccretR_optional_elements])
  if (!is.null(missing_values)) warning(missing_values, call. = FALSE)

  return(AccretR_result)
}
