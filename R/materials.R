# Read the material data file. It has one row per material and quantity, described in ?AccretR_materials.
AccretR_read_materials <- function(file){
  if (!file.exists(file)) {
    stop("The material data file was not found: ", file, call. = FALSE)
  }
  lines <- readLines(file, encoding = "UTF-8", warn = FALSE)
  lines[1] <- sub("^\xef\xbb\xbf", "", lines[1], useBytes = TRUE) # Excel starts a "CSV UTF-8" file with a byte order mark
  read.csv(text = lines, colClasses = c(value = "numeric", uncertainty = "numeric", minimum = "numeric", maximum = "numeric"))
}

# Elements that every material must have, and elements that a material may lack. notes/nickel-chromium-manganese-phosphorus.md explains how missing values are treated.
AccretR_main_elements <- c("H", "C", "Mg", "Al", "Si", "S", "Ca", "Fe", "O", "Na", "K", "Cl", "N")
AccretR_optional_elements <- c("Ni", "Cr", "Mn", "P")
AccretR_elements <- c(AccretR_main_elements, AccretR_optional_elements)
# Units of the 19 numbers that describe a material, in their order.
AccretR_material_units <- c(setNames(rep("wt. %", 13), AccretR_main_elements), density = "kg/m^3", heat_capacity = "J/(kg K)", setNames(rep("wt. %", 4), AccretR_optional_elements))

#' Composition of a material in the data file
#'
#' Looks up one material in [AccretR_materials], in the form that the argument `material_list` of [AccretR()] expects. This is the way to use the rows without an object of their own, such as the compositions of the 2021 model.
#'
#' @param materials Data frame with the columns of [AccretR_materials].
#' @param name Name of the material in the column `material`, such as `"CM_2021"`.
#' @return A vector of 19 numbers, in the order described in [CI_composition]. Ni, Cr, Mn and P are `NA` if the data frame has no value for them. A material with a missing, repeated or impossible value gives an error.
#' @examples
#' AccretR_material(AccretR_materials, "Comet_67P_2021")
#' @export
AccretR_material <- function(materials, name){
  units <- AccretR_material_units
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

#' Material data
#'
#' Composition, density and heat capacity of every material in AccretR, with units, uncertainties and sources. The installed file is `system.file("extdata", "AccretR_materials.csv", package = "AccretR")`.
#'
#' Names that end in `_2021` are the chondrite and comet compositions of version 2.0.0, which the recipe `"Europa2021"` uses. [AccretR()] uses only the uncertainties of hydrogen, and only with `vary_hydrogen = TRUE`, as described in [hydrogen_uncertainty]. The sources, scaling and limits are described in the [notes](https://github.com/mmelwani/AccretR/tree/master/notes).
#'
#' @format A data frame with one row for each material and quantity:
#' \describe{
#'   \item{material}{Name of the material.}
#'   \item{quantity}{Symbol of the element, `density` or `heat_capacity`.}
#'   \item{value}{Value, or `NA` if there is none.}
#'   \item{unit}{`wt. %`, `kg/m^3` or `J/(kg K)`.}
#'   \item{uncertainty}{1 sigma, in the same unit. `NA` if it is unknown.}
#'   \item{source}{Where the value and its uncertainty come from.}
#'   \item{minimum, maximum}{Range of published values, in the same unit, for hydrogen in CI, CM, CV, CO and CK chondrites. `NA` for all other rows. [AccretR()] uses the range and not the uncertainty if a row has both.}
#' }
#' @export
AccretR_materials <- AccretR_read_materials(system.file("extdata", "AccretR_materials.csv", package = "AccretR"))

#' Materials to build a body from
#'
#' Compositions for the argument `material_list` of [AccretR()].
#'
#' - `CI_composition`, `CM_composition`, `CV_composition`, `CO_composition`, `CK_composition` and `CR_composition` are groups of carbonaceous chondrites.
#' - `Comet_67P_ice_rich` and `Comet_67P_dust_rich` are comet 67P/Churyumov-Gerasimenko with 3 and 7 parts dust to 1 part ice by mass.
#' - `Ryugu` and `Bennu` are samples of these asteroids.
#' - `Water_ice` is pure water ice.
#'
#' [AccretR_materials] has the units and sources of the values.
#'
#' @format Vectors of 19 numbers: H, C, Mg, Al, Si, S, Ca, Fe, O, Na, K, Cl and N in wt. %, density in kg/m^3, heat capacity in J/(kg K), and Ni, Cr, Mn and P in wt. %. `NA` marks a missing value, which only the last four can have.
#' @examples
#' # A mix of ice and CM chondrite for material_list
#' list(list("Ice", Water_ice), list("CM", CM_composition))
#' @name materials
NULL

#' @rdname materials
#' @export
CI_composition <- AccretR_material(AccretR_materials, "CI")

#' @rdname materials
#' @export
CM_composition <- AccretR_material(AccretR_materials, "CM")

#' @rdname materials
#' @export
CV_composition <- AccretR_material(AccretR_materials, "CV")

#' @rdname materials
#' @export
Comet_67P_ice_rich <- AccretR_material(AccretR_materials, "Comet_67P_ice_rich") # 3 parts dust to 1 part ice by mass

#' @rdname materials
#' @export
Comet_67P_dust_rich <- AccretR_material(AccretR_materials, "Comet_67P_dust_rich") # 7 parts dust to 1 part ice by mass

#' @rdname materials
#' @export
CO_composition <- AccretR_material(AccretR_materials, "CO")

#' @rdname materials
#' @export
CK_composition <- AccretR_material(AccretR_materials, "CK")

#' @rdname materials
#' @export
CR_composition <- AccretR_material(AccretR_materials, "CR")

#' @rdname materials
#' @export
Ryugu <- AccretR_material(AccretR_materials, "Ryugu")

#' @rdname materials
#' @export
Bennu <- AccretR_material(AccretR_materials, "Bennu")

#' @rdname materials
#' @export
Water_ice <- AccretR_material(AccretR_materials, "Water_ice")

# Check a material_list, and give every material 19 numbers. A material with 15 numbers has no value for Ni, Cr, Mn and P.
AccretR_complete_materials <- function(material_list){
  lapply(material_list, function(material) {
    values <- as.numeric(material[[2]])
    if (!length(values) %in% c(15, 19)) {
      stop("Material '", material[[1]], "' must have 15 numbers (13 elements, density and heat capacity) or 19, with Ni, Cr, Mn and P last. It has ", length(values), ".", call. = FALSE)
    }
    if (anyNA(values[1:15])) stop("Material '", material[[1]], "' has a missing value. Only Ni, Cr, Mn and P may be missing.", call. = FALSE)
    list(material[[1]], setNames(c(values, rep(NA_real_, 19 - length(values))), names(AccretR_material_units)))
  })
}

# Text of the warning about elements that are lower limits, or NULL if there are none. in_mix tells which materials are in the mix of at least one body. missing_share is the mean share of the body's mass without a value, in %, for each optional element.
AccretR_missing_value_warning <- function(material_list, in_mix, missing_share, tracked){
  lower_limit <- names(which(tracked & missing_share > 0))
  if (length(lower_limit) == 0) return(NULL)
  lines <- vapply(lower_limit, function(element) {
    lacks <- in_mix & vapply(material_list, function(material) is.na(material[[2]][[element]]), logical(1))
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
