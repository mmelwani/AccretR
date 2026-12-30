#' Hydrogen that differs between bodies
#'
#' With `vary_hydrogen = TRUE`, [AccretR()] gives the materials of every body a hydrogen content drawn at random from its uncertainty. The results then show how much the maximal water depends on the measured hydrogen of the meteorites. The default, `FALSE`, uses the same hydrogen in every body.
#'
#' The hydrogen of a material is drawn once for each body, so all particles of that material in the body have the same composition. Water is added to the material, or removed from it, until its hydrogen has the drawn value. Its oxygen therefore changes too, and the other elements are diluted or concentrated. Density and heat capacity do not change.
#'
#' Only hydrogen varies. Five of the six chondrite groups have no published uncertainty for each of the other elements in the sources of [AccretR_materials].
#'
#' @section Uncertainties in the package:
#' - CR chondrites, Ryugu and Bennu: a normal distribution around the value in [AccretR_materials], with the standard deviation in its column `uncertainty`. A draw of 0 or less is repeated. For CR, it is the uncertainty of the group average, which is smaller than the difference between meteorites.
#' - CI, CM, CV, CO and CK chondrites: any value between the columns `minimum` and `maximum` is equally likely. The limits come from published values for each group and are not a measured distribution. For CI and CM, the range runs from the lower values measured after heating to 120 °C up to the default value. The value in [AccretR_materials] is at one end of each range, so the average hydrogen changes.
#' - Comets, water ice and the compositions of the 2021 model have no uncertainty, so their hydrogen stays fixed. A message names such materials.
#'
#' A material is recognized by its elements and not by its name. A composition with other numbers has no uncertainty unless the call gives one.
#'
#' @section Uncertainties of other materials:
#' An entry of `material_list` can have a third element named `hydrogen`, in wt. %. It takes priority over the uncertainty in the package.
#'
#' - `list("Mine", composition, hydrogen = c(sd = 0.1))`: normal distribution around the hydrogen of `composition`
#' - `list("Mine", composition, hydrogen = c(min = 0.5, max = 0.9))`: any value in the range is equally likely
#'
#' The sources, the method and a check by hand are in the [note on hydrogen uncertainty](https://github.com/mmelwani/AccretR/blob/master/notes/hydrogen-uncertainty.md).
#'
#' @examples
#' # Europa from CM and CO chondrites. The figures are saved in the working directory.
#' old_dir <- setwd(tempdir())
#' result <- AccretR(body = "Europa",
#'                   material_list = list(list("CM", CM_composition), list("CO", CO_composition)),
#'                   vary_hydrogen = TRUE, bootstrap_n = 50, cores = 2)
#' result[["2.5th percentile maximum H2O wt. %"]]
#' result[["97.5th percentile maximum H2O wt. %"]]
#' setwd(old_dir)
#' @name hydrogen_uncertainty
NULL

# Hydrogen in pure water, in wt. %
AccretR_water_hydrogen <- function() 100*2*H_molar_mass/H2O_molar_mass

# Composition after adding water to a material, or removing it, until its hydrogen is `hydrogen`. All values are in wt. %, and the total stays the same if it is 100.
AccretR_set_hydrogen <- function(composition, hydrogen){
  water_hydrogen <- AccretR_water_hydrogen()
  water_added <- 100*(hydrogen - composition[["H"]])/(water_hydrogen - hydrogen) # g per 100 g of the material. Negative if water is removed
  composition[["H"]] <- composition[["H"]] + water_added*water_hydrogen/100
  composition[["O"]] <- composition[["O"]] + water_added*(1 - water_hydrogen/100)
  100*composition/(100 + water_added)
}

# Uncertainty of hydrogen for each material, as c(sd = ) or c(min = , max = ) in wt. %, or NULL if there is none. `entries` is material_list as the user gave it, and `material_list` has 19 numbers for every material.
AccretR_hydrogen_uncertainties <- function(entries, material_list, materials = AccretR_materials){
  known <- materials[materials$quantity == "H" & (!is.na(materials$uncertainty) | !is.na(materials$minimum)), ]
  known_elements <- lapply(known$material, function(name) AccretR_material(materials, name)[-(14:15)])
  lapply(seq_along(entries), function(i) {
    composition <- material_list[[i]][[2]][AccretR_elements]
    uncertainty <- entries[[i]][["hydrogen"]]
    if (is.null(uncertainty)) {
      row <- match(TRUE, vapply(known_elements, identical, logical(1), unname(composition)))
      if (is.na(row)) return(NULL)
      uncertainty <- if (is.na(known$minimum[row])) c(sd = known$uncertainty[row]) else c(min = known$minimum[row], max = known$maximum[row])
    }
    AccretR_check_hydrogen(uncertainty, composition, material_list[[i]][[1]])
  })
}

# Stop if an uncertainty of hydrogen cannot be used. Returns the uncertainty.
AccretR_check_hydrogen <- function(uncertainty, composition, name){
  water_hydrogen <- AccretR_water_hydrogen()
  is_sd <- identical(names(uncertainty), "sd")
  is_range <- identical(names(uncertainty), c("min", "max"))
  valid <- is.numeric(uncertainty) && all(is.finite(uncertainty)) &&
    ((is_sd && uncertainty > 0 && uncertainty < water_hydrogen) || (is_range && uncertainty[[1]] >= 0 && uncertainty[[1]] < uncertainty[[2]] && uncertainty[[2]] < water_hydrogen))
  if (!valid) {
    stop("The hydrogen uncertainty of '", name, "' must be c(sd = ) or c(min = , max = ) in wt. %, above zero and below the ", round(water_hydrogen, 2), " wt. % of pure water. Only min may be zero.", call. = FALSE)
  }
  lowest <- if (is_sd) 0 else uncertainty[["min"]]
  if (composition[["H"]] >= water_hydrogen || AccretR_set_hydrogen(composition, lowest)[["O"]] < 0) {
    stop("The hydrogen of '", name, "' cannot vary, because it has too little oxygen for its hydrogen to be removed as water.", call. = FALSE)
  }
  uncertainty
}

# Draw the hydrogen of each material for one body. `composition` has one row per element and one column per material.
AccretR_vary_hydrogen <- function(composition, uncertainties){
  for (i in which(lengths(uncertainties) > 0)) {
    uncertainty <- uncertainties[[i]]
    if (names(uncertainty)[1] == "sd") {
      repeat {
        hydrogen <- rnorm(1, composition["H", i], uncertainty[["sd"]])
        if (hydrogen > 0 && hydrogen < AccretR_water_hydrogen()) break
      }
    } else {
      hydrogen <- runif(1, uncertainty[["min"]], uncertainty[["max"]])
    }
    composition[, i] <- AccretR_set_hydrogen(composition[, i], hydrogen)
  }
  composition
}
