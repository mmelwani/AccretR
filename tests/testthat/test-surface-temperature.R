# Expected values are the hand calculations in notes/surface-temperature.md, for a Europa of 4.799e22 kg and 1560.8 km.
europa_temperature <- function(heat_capacity, water, T_nebula = 30) AccretR_surface_temperature(4.799e22, 1560.8e3, heat_capacity, water, T_nebula)

test_that("the surface temperature matches hand calculations of Lunine and Stevenson (1982), Equation 25", {
  expect_equal(europa_temperature(500, 0), 2082.083, tolerance = 1e-5)      # no water
  expect_equal(europa_temperature(500, 0.1276), 2002.973, tolerance = 1e-5) # melting and vaporization
  expect_equal(europa_temperature(3000, 0.8), 308.151, tolerance = 1e-5)    # melting only
  expect_equal(europa_temperature(4300, 0.1276), 268.614, tolerance = 1e-5) # too cold to melt
})

test_that("melting and vaporization do not cool the surface below their own temperatures", {
  expect_equal(europa_temperature(2510, 0.1276), 375.515, tolerance = 1e-5)
  expect_equal(europa_temperature(4300, 0.5, T_nebula = 40), 273.15, tolerance = 1e-5)
})

test_that("the surface temperature of a Europa made of the v2.0.0 CM composition does not depend on particle size", {
  temperature <- vapply(c(100e3, 30e3), function(particle_radius_m) {
    result <- run_accretr(body = "Europa", material_list = list(list("CM", v2_materials$CM_composition)), material_prob = 1,
                          particle_radius_fn = eval(bquote(function(r) runif(1, 0.99, 1.01)*.(particle_radius_m))), bootstrap_n = 2, cores = 2, seed = 1)
    result[["Mean surface temperature, upper limit without radiation (K)"]]
  }, numeric(1))
  expect_lt(max(abs(temperature/2003 - 1)), 0.005)
  expect_lt(abs(temperature[2]/temperature[1] - 1), 0.001)
})
