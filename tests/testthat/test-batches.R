# Particles in batches against particles one by one. notes/particle-batches.md has the method and its limits.
europa <- AccretR_body_presets$Europa

# One particle at a time, as in v2.0.0. It takes the arguments of AccretR_accrete() and returns the same list.
accrete_one_by_one <- function(body_preset, seed_radius_m, particle_radius_fn, particle_prob, density) {
  mass_by_material <- numeric(length(density))
  mass <- 0
  radius <- seed_radius_m
  E_accretion <- 0
  N_particles <- 0
  repeat {
    particle_radius <- if ("n" %in% names(formals(particle_radius_fn))) particle_radius_fn(radius, 1) else particle_radius_fn(radius)
    material <- sample.int(length(density), 1, prob = particle_prob)
    particle_mass <- 4/3*pi*particle_radius^3*density[material]
    mass_by_material[material] <- mass_by_material[material] + particle_mass
    mass <- mass + particle_mass
    radius <- body_preset$growth_track(mass/Earth_mass_kg)*Earth_radius_m
    E_accretion <- E_accretion + G*mass*particle_mass/radius
    N_particles <- N_particles + 1
    if (radius >= body_preset$termination_radius_m) break
  }
  list(mass_by_material = mass_by_material, mass = mass, radius = radius, E_accretion = E_accretion, N_particles = N_particles)
}

# Run AccretR() with the loop above. The workers load the installed package and would not see the replacement, so the bodies are built in this session.
with_one_by_one <- function(code) {
  local_mocked_bindings(AccretR_accrete = accrete_one_by_one, parLapply = function(cl, X, fun) lapply(X, fun), .package = "AccretR")
  force(code)
}

test_that("equal particles give the same body in batches and one by one", {
  settings <- list(europa, 500, function(r, n) rep(25e3, n), particle_prob = 1, density = 2270)
  batches <- do.call(AccretR_accrete, settings)
  expect_gt(batches$N_particles, 1e5)
  expect_equal(batches, do.call(accrete_one_by_one, settings), tolerance = 1e-10)
  # By hand: the particles needed for the mass at which the growth track reaches the termination radius.
  final_mass <- (europa$termination_radius_m/Earth_radius_m/1.0720)^(1/0.306)*Earth_mass_kg
  expect_equal(batches$N_particles, ceiling(final_mass/(4/3*pi*25e3^3*2270)))
})

test_that("a size that depends on the radius of the body is at most 0.1% of the mass out of date", {
  settings <- list(europa, 1e5, function(r, n) rep(0.035*r, n), particle_prob = 1, density = 2270)
  batches <- do.call(AccretR_accrete, settings)
  single <- do.call(accrete_one_by_one, settings)
  more_particles <- batches$N_particles/single$N_particles - 1
  expect_gt(more_particles, 0) # Batches were used.
  expect_lt(more_particles, 0.001)
  expect_lt(abs(batches$E_accretion/batches$mass/(single$E_accretion/single$mass) - 1), 0.001)
})

test_that("batches and single particles agree statistically", {
  bodies <- 30
  run <- function(seed) run_accretr(recipe = "Europa2021", particle_radius_fn = function(r, n) runif(n, 0.5, 1.5)*30000, bootstrap_n = bodies, cores = 2, seed = seed)
  batches <- run(1)
  single <- with_one_by_one(run(2))
  quantities <- c(paste(AccretR_main_elements, "wt. %"), "maximum H2O wt. %", "number of particles", "total body radius (m)", "total body mass (kg)", "accretion energy (J)",
                  "surface temperature, upper limit without radiation (K)")
  for (quantity in quantities) {
    value <- function(result, statistic) result[[paste(statistic, quantity)]]
    standard_error <- sqrt((value(batches, "Standard deviation")^2 + value(single, "Standard deviation")^2)/bodies)
    expect_lt(abs(value(batches, "Mean") - value(single, "Mean")), 4*standard_error, label = quantity)
    # The standard error of the logarithm of a ratio of two standard deviations is sqrt(1/(bodies - 1)).
    expect_lt(abs(log(value(batches, "Standard deviation")/value(single, "Standard deviation"))), 4*sqrt(1/(bodies - 1)), label = quantity)
  }
  # From notes/number-or-mass-fractions.md, for many particles.
  expect_lt(abs(batches[["Mean maximum H2O wt. %"]] - 3.548), 0.01)
})

test_that("runaway growth uses no batches", {
  case <- list(recipe = "Europa2021", bootstrap_n = 5, cores = 1, seed = 1)
  expect_equal(run_case(case), with_one_by_one(run_case(case)), tolerance = 1e-12)
})

test_that("a size function with and without the argument n gives the same result", {
  accrete <- function(particle_radius_fn) {
    set.seed(1)
    AccretR_accrete(europa, 500, particle_radius_fn, particle_prob = c(1, 2), density = c(1570, 2270))
  }
  expect_identical(accrete(function(r, n) runif(n, 0.5, 1.5)*40000), accrete(function(r) runif(1, 0.5, 1.5)*40000))
  expect_error(accrete(function(r, n) runif(1, 0.5, 1.5)*40000), "must return n radii. It returned 1")
})
