#' Mixes of materials that differ between bodies
#'
#' Functions for the argument `material_prob` of [AccretR()] that give every body its own mix. They show how much the results depend on fractions that are poorly known. They answer different questions, so their ranges should be reported separately and not added together.
#'
#' `AccretR_jupiter_distance_rule()` keeps the rule of Melwani Daswani et al. (2021), in which the fraction of a material is 1/d^2, where d is its distance from Jupiter. For every body, it multiplies each distance by exp(z), where z is a random number from a normal distribution with a mean of 0 and a standard deviation of `width`. With a width of 0.2, about two thirds of the distances are within a factor of 1.22 of the given value. The width is an assumption and has no default, because Desch et al. (2018), the source of the chondrite distances, give one modeled distance for each group, without an error. The 2021 model used the rule with `material_prob_type = "number"`.
#'
#' **The distance rule is only for the moons of Jupiter.** The rule has no upper limit close to the planet, so distances from another planet do not give meaningful fractions. For the moons of other planets, use `AccretR_supply_delivery()` with inputs for that planet.
#'
#' `AccretR_any_mix()` makes every set of mass fractions that adds up to 1 equally likely (a Dirichlet distribution with all parameters equal to 1). It needs `material_prob_type = "mass"`. It shows what the materials allow if nothing is known about their fractions. The result depends on which materials are in the list.
#'
#' `AccretR_supply_delivery()` groups the materials into reservoirs, such as the regions inside and outside 10 AU from the Sun. The mass fraction of a reservoir is proportional to its supply (the mass of the reservoir) multiplied by its delivery (the fraction of that mass that reached the disk in which the moon formed). For every body, the supply and the delivery are drawn between their limits, uniformly in the logarithm. The materials of a reservoir share its mass, and every division between them is equally likely. It needs `material_prob_type = "mass"`. The limits have no defaults, because they depend on the planet and are poorly known. The note on supply and delivery has values for Jupiter.
#'
#' The methods, their limits and checks by hand are in the [note on material mixes](https://github.com/mmelwani/AccretR/blob/master/notes/material-mixes.md) and the [note on supply and delivery](https://github.com/mmelwani/AccretR/blob/master/notes/supply-delivery-mixes.md).
#'
#' @param distance_AU Distance of each material from Jupiter in AU, in the order of `material_list`.
#' @param width Standard deviation of the natural logarithm of each distance. 0 gives fixed fractions.
#' @param n_materials Number of materials in `material_list`.
#' @param reservoir Name of the reservoir of each material, in the order of `material_list`.
#' @param supply,delivery Named lists with one entry for each reservoir, either a lower and an upper limit or a single fixed value. Only the ratios between reservoirs matter, so one reservoir can be set to 1.
#' @return A function without arguments that returns one set of fractions each time it is called.
#' @references
#' Melwani Daswani et al. (2021), <https://doi.org/10.1029/2021GL094143>.
#'
#' Desch et al. (2018), <https://doi.org/10.3847/1538-4365/aad95f>.
#' @examples
#' # Fractions for two bodies, from materials 0.6 and 0.76 AU from Jupiter
#' fractions <- AccretR_jupiter_distance_rule(c(0.6, 0.76), width = 0.2)
#' fractions()
#' fractions()
#'
#' # Two inner chondrites and one outer chondrite, with the values for Jupiter
#' fractions <- AccretR_supply_delivery(c("outer", "inner", "inner"),
#'                                      supply = list(inner = 1, outer = c(2, 5)),
#'                                      delivery = list(inner = 1, outer = c(1/49, 1/3)))
#' fractions()
#'
#' # Europa from any mix of three chondrites. The figures are saved in the working directory.
#' old_dir <- setwd(tempdir())
#' result <- AccretR(body = "Europa",
#'                   material_list = list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition)),
#'                   material_prob = AccretR_any_mix(3), material_prob_type = "mass",
#'                   bootstrap_n = 50, cores = 2)
#' result[["2.5th percentile maximum H2O wt. %"]]
#' result[["97.5th percentile maximum H2O wt. %"]]
#' setwd(old_dir)
#' @name material_mixes
NULL

#' @rdname material_mixes
#' @export
AccretR_jupiter_distance_rule <- function(distance_AU, width){
  if (!(is.numeric(distance_AU) && length(distance_AU) > 0 && all(is.finite(distance_AU)) && all(distance_AU > 0))) {
    stop("distance_AU must have a distance above zero for each material.")
  }
  if (missing(width) || !(is.numeric(width) && length(width) == 1 && is.finite(width) && width >= 0)) {
    stop("width must be a single number, 0 or higher. It has no default, because it is an assumption of the user.")
  }
  function() 1/(distance_AU*exp(rnorm(length(distance_AU), 0, width)))^2
}

#' @rdname material_mixes
#' @export
AccretR_any_mix <- function(n_materials){
  if (!(is.numeric(n_materials) && length(n_materials) == 1 && is.finite(n_materials) && n_materials >= 1 && n_materials == round(n_materials))) {
    stop("n_materials must be a single whole number, 1 or higher.")
  }
  # Exponential random numbers divided by their sum have the Dirichlet distribution with all parameters 1.
  draw <- function() {
    share <- rexp(n_materials)
    share/sum(share)
  }
  structure(draw, class = c("AccretR_mass_fractions", "function"))
}

#' @rdname material_mixes
#' @export
AccretR_supply_delivery <- function(reservoir, supply, delivery){
  if (!(is.character(reservoir) && length(reservoir) > 0 && !anyNA(reservoir) && all(nzchar(reservoir)))) {
    stop("reservoir must have the name of a reservoir for each material.")
  }
  reservoirs <- unique(reservoir)
  supply <- AccretR_reservoir_limits(supply, "supply", reservoirs)
  delivery <- AccretR_reservoir_limits(delivery, "delivery", reservoirs)
  if (all(supply[2, ]*delivery[2, ] == 0)) {
    stop("At least one reservoir must have both a supply and a delivery above zero.")
  }
  index <- match(reservoir, reservoirs)
  draw_between <- function(limits) {
    position <- runif(ncol(limits))
    # Equal limits are returned unchanged, so that a fixed value can be 0.
    ifelse(limits[1, ] == limits[2, ], limits[1, ], limits[1, ]*(limits[2, ]/limits[1, ])^position)
  }
  draw <- function() {
    mass <- draw_between(supply)*draw_between(delivery)
    # Exponential random numbers divided by their sum make every division within a reservoir equally likely.
    share <- rexp(length(index))
    share <- share/rowsum(share, index)[index]
    fractions <- mass[index]*share
    fractions/sum(fractions)
  }
  structure(draw, class = c("AccretR_mass_fractions", "function"))
}

# Check the supply or delivery of the reservoirs. Returns a matrix with the lower limits in row 1, the upper limits in row 2 and one column for each reservoir.
AccretR_reservoir_limits <- function(limits, name, reservoirs){
  if (!(is.list(limits) && !anyDuplicated(names(limits)) && setequal(names(limits), reservoirs))) {
    stop(name, " must be a named list with one entry for each reservoir (", paste(reservoirs, collapse = ", "), ").", call. = FALSE)
  }
  vapply(reservoirs, function(one) {
    value <- limits[[one]]
    if (!(is.numeric(value) && length(value) %in% 1:2 && all(is.finite(value)) && all(value >= 0))) {
      stop(name, " of ", one, " must be one number or two limits, and not negative.", call. = FALSE)
    }
    value <- rep_len(value, 2)
    if (value[1] > value[2] || (value[1] == 0 && value[2] > 0)) {
      stop(name, " of ", one, " must have a lower limit above zero and an upper limit that is not smaller.", call. = FALSE)
    }
    value
  }, numeric(2), USE.NAMES = FALSE)
}

# Stop if material_prob, or the fractions that it returns if it is a function, cannot be used. Returns the fractions.
AccretR_check_fractions <- function(fractions, n_materials){
  if (length(fractions) != n_materials) {
    stop("material_prob must have the same length as material_list (", n_materials, " entries).", call. = FALSE)
  }
  if (!(is.numeric(fractions) && all(is.finite(fractions)) && all(fractions >= 0) && any(fractions > 0))) {
    stop("material_prob must contain finite numbers that are not negative, and at least one above zero.", call. = FALSE)
  }
  fractions
}
