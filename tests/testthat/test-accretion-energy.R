# A uniform sphere releases 3GM/5R per kilogram as it accretes, whatever the size of the particles. The growth track gives 1.6% less, as described in notes/accretion-energy.md.
europa_energy <- function(particle_radius_m) {
  # The 1% spread in size keeps the bodies from being identical, because the histograms fail when every value is the same.
  result <- run_accretr(body = "Europa", material_list = list(list("CM", CM_composition)), material_prob = 1,
                        particle_radius_fn = eval(bquote(function(r) runif(1, 0.99, 1.01)*.(particle_radius_m))), bootstrap_n = 2, cores = 2, seed = 1)
  mass <- result[["Mean total body mass (kg)"]]
  c(per_kg = result[["Mean accretion energy (J)"]]/mass,
    uniform_sphere = 3/5*G*mass/result[["Mean total body radius (m)"]])
}

test_that("accretion energy matches a uniform sphere and does not depend on particle size", {
  large <- europa_energy(100e3)
  small <- europa_energy(30e3)
  expect_lt(abs(large[["per_kg"]]/large[["uniform_sphere"]] - 1), 0.02)
  expect_lt(abs(small[["per_kg"]]/small[["uniform_sphere"]] - 1), 0.02)
  expect_lt(abs(small[["per_kg"]]/large[["per_kg"]] - 1), 0.01)
})
