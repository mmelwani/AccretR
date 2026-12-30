# Spread of the maximal water of Europa from each source of uncertainty. Prints the table in europa-water-spread.md, in a few minutes.
library(AccretR)
bodies <- 2000

chondrites <- list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition),
                   list("CO", CO_composition), list("CK", CK_composition), list("CR", CR_composition))
# The seven materials of the 2021 model, with the current compositions, and their distances from Jupiter in AU
mix_2021 <- append(chondrites, list(list("Comet", Comet_67P_ice_rich)), after = 3)
distance <- c(12, 0.76, 0.6, 12, 0.72, 0.6, 0.84)
runaway_growth <- function(r, n) runif(n, 0.1*r, 0.5*r)

# Mean, standard deviation and 95% range of the maximal water in wt. %, as one row of the table
water <- function(...) {
  # The warning about nickel in the comet and the message about its fixed hydrogen do not matter here.
  result <- suppressMessages(suppressWarnings(AccretR(body = "Europa", bootstrap_n = bodies, seed = 2021, out_file = NA, ...)))
  value <- function(statistic) result[[paste(statistic, "maximum H2O wt. %")]]
  sprintf("%.2f ± %.2f | %.2f to %.2f", value("Mean"), value("Standard deviation"), value("2.5th percentile"), value("97.5th percentile"))
}

# A function that returns the same fractions every time gives percentiles as well.
fixed <- list(material_list = mix_2021, material_prob = AccretR_jupiter_distance_rule(distance, width = 0))
distances <- list(material_list = mix_2021, material_prob = AccretR_jupiter_distance_rule(distance, width = 0.2))
any_mix <- list(material_list = chondrites, material_prob = AccretR_any_mix(6), material_prob_type = "mass")
large <- list(particle_radius_fn = runaway_growth)
hydrogen <- list(vary_hydrogen = TRUE)

runs <- list(
  "Particles of 50 to 150 km" = fixed,
  "Particles from runaway growth" = c(fixed, large),
  "Distances" = distances,
  "Hydrogen" = c(fixed, hydrogen),
  "Distances and hydrogen" = c(distances, hydrogen),
  "Distances, hydrogen and runaway growth" = c(distances, hydrogen, large),
  "Any mix" = any_mix,
  "Any mix and hydrogen" = c(any_mix, hydrogen),
  "Any mix, hydrogen and runaway growth" = c(any_mix, hydrogen, large)
)

# The figures are saved in the working directory.
old_dir <- setwd(tempdir())
rows <- vapply(runs, function(run) do.call(water, run), character(1))
setwd(old_dir)
cat("| Source of the spread | Mean ± standard deviation | 95% range |\n|---|---|---|\n")
cat(sprintf("| %s | %s |\n", names(rows), rows), sep = "")
