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

# Radii of the next n particles, in meters. A particle_radius_fn with an argument called n returns all of them in one call. Any other is called once per particle.
AccretR_particle_radii <- function(particle_radius_fn, total_body_radius, n){
  if (!"n" %in% names(formals(particle_radius_fn))) return(vapply(seq_len(n), function(i) particle_radius_fn(total_body_radius), numeric(1)))
  radii <- particle_radius_fn(total_body_radius, n = n)
  if (length(radii) != n) stop("particle_radius_fn has an argument n, so it must return n radii. It returned ", length(radii), " for n = ", n, ".", call. = FALSE)
  radii
}

# Accrete particles until the body reaches its termination radius, and return the mass of each material and the state of the body.
#
# Particles are drawn in batches, which are faster than single particles. All particles of a batch get their size from the radius that the body has when the batch starts. A batch ends early once it has added the fraction AccretR_batch_growth to the mass of the body, so that radius is never out of date by more than this fraction of the mass. The mass, radius and energy are calculated after every particle, as they are without batches. notes/particle-batches.md has the details.
#   particle_prob, density  Probability and density (kg/m^3) of each material.
AccretR_batch_growth <- 0.001
AccretR_accrete <- function(body_preset, seed_radius_m, particle_radius_fn, particle_prob, density){
  n_materials <- length(density)
  mass_by_material <- numeric(n_materials) # kg
  total_body_mass <- 0
  # Start with a seed. For an icy moon, 10 m is appropriate. For a planet, <273 K temperatures are maintained until planet radius is = 500 m (Solomon 1979, Toksoz et al. 1978, Hanks & Anderson 1969, McSween et al. 2002).
  total_body_radius <- seed_radius_m
  E_accretion <- 0
  N_particles <- 0
  mean_particle_mass <- Inf

  while (N_particles == 0 || total_body_radius < body_preset$termination_radius_m) {
    # Batches of fewer than 20 particles save no time, and larger ones than 10,000 save no more.
    n <- min(10000, ceiling(AccretR_batch_growth*total_body_mass/mean_particle_mass))
    if (n < 20) n <- 1

    particle_radius <- AccretR_particle_radii(particle_radius_fn, total_body_radius, n)
    # Select materials based on material_prob and material_prob_type. sample.int() normalizes the probabilities to 1.
    material <- sample.int(n_materials, n, replace = TRUE, prob = particle_prob)
    particle_mass <- 4/3*pi*particle_radius^3*density[material] # kg

    # Mass and radius of the body after each particle, according to its growth track (given in Earth radii and masses, from Sotin et al. 2007 (Icarus), modified to fit specific bodies).
    body_mass <- total_body_mass + cumsum(particle_mass)
    body_radius <- body_preset$growth_track(body_mass/Earth_mass_kg)*Earth_radius_m

    if (n > 1) {
      # Drop the particles after the one that completes the body or reaches the growth limit of the batch.
      last <- match(TRUE, body_radius >= body_preset$termination_radius_m | body_mass > (1 + AccretR_batch_growth)*total_body_mass, nomatch = n)
      if (last < n) {
        n <- last
        kept <- seq_len(n)
        material <- material[kept]
        particle_mass <- particle_mass[kept]
        body_mass <- body_mass[kept]
        body_radius <- body_radius[kept]
      }
      for (i in seq_len(n_materials)) mass_by_material[i] <- mass_by_material[i] + sum(particle_mass[material == i])
    } else {
      mass_by_material[material] <- mass_by_material[material] + particle_mass
    }

    # E_accretion is the gravitational energy released by all impacts so far, in J: the sum of G*M*m/R over impacts of mass m. It is the discrete form of the heating term in Equation 1 of Bierson and Nimmo (2020), https://doi.org/10.3847/2041-8213/aba11a. It assumes impacts at escape velocity by particles much smaller than the body, and does not subtract radiation.
    E_accretion <- E_accretion + G*sum(body_mass*particle_mass/body_radius)

    N_particles <- N_particles + n
    # The next batch size is based on the last batch if it was large enough, and otherwise on all particles so far.
    mean_particle_mass <- if (n >= 20) (body_mass[n] - total_body_mass)/n else body_mass[n]/N_particles
    total_body_mass <- body_mass[n]
    total_body_radius <- body_radius[n]
  }
  list(mass_by_material = mass_by_material, mass = total_body_mass, radius = total_body_radius, E_accretion = E_accretion, N_particles = N_particles)
}
