# Particles in batches

`AccretR()` draws small particles in batches, because R is much faster with one call for many numbers than with many calls for one.

## Method

The mass M, radius R and energy E of the body are calculated after every particle i:

Mᵢ = M₀ + Σ mₖ (k = 1 to i), Rᵢ from the growth track, E = Σ G Mᵢ mᵢ/Rᵢ

M₀ is the mass (kg) at the start of the batch and mₖ is the mass (kg) of particle k.

- The body stops at the first particle that reaches the termination radius. Later particles of the batch are dropped.
- `particle_radius_fn` gets the radius that the body has at the start of the batch. A batch also ends once it has added 0.1% to the mass of the body, so a particle size is never based on a mass that is more than 0.1% out of date.
- A batch has at least 20 particles, because smaller ones save no time. Particles are therefore accreted one by one until the body has more than about 20,000 particles. Runaway growth in the 2021 recipe needs about 350 and 100 km particles about 3,200, so neither uses batches.
- The batch size depends only on particles that were accreted earlier, so it does not favor any size or material.
- The body keeps the mass of each material. Element masses and heat capacity are calculated from these after the last particle.

## Limits

- If the particle size does not depend on the radius of the body, batches add no approximation.
- If it does, the size is that of a slightly smaller body. With R ∝ M^0.306, 0.1% in mass is 0.03% in radius. For a size proportional to the radius, particles have at most 0.1% less mass, and the body needs at most 0.1% more particles.
- The limits of 0.1% and 20 particles control accuracy and speed. They are numerical settings with no physical meaning.

## Comparison with single particles

Batches agree with a loop that accretes one particle at a time. For 30 km particles, and for sizes of 0.02 to 0.04 times the radius of the body, 100 bodies of each kind have the same means within four standard errors. The comparison covers the elements, maximal water, number of particles, final mass and radius, accretion energy and surface temperature. `tests/testthat/test-batches.R` repeats a smaller version of it.

## Time

The runs used 3 workers on a machine with 4 processor cores. Times include starting the workers and saving the figures.

| Run | Particles per body | Earlier code (s) | With batches (s) |
|---|---|---|---|
| 2021 recipe, 300 bodies | 347 | 6.2 | 4.4 |
| 100 km particles, 100 bodies | 3,200 | 7.4 | 4.9 |
| 10 km particles, 100 bodies | 3.2 million | about 3,500 | 23 |

The value of 3,500 s is an estimate from 106 s for 3 bodies on 3 workers.

Smaller particles still take longer than a minute. The estimates below use 0.17 µs per particle, measured with 10 km particles on one worker.

| Particle radius | Particles per Europa | Time per Europa |
|---|---|---|
| 0.5 to 1.5 km | 3 × 10⁹ | 9 minutes |
| 1 to 1,000 m (Type B) | 1.6 × 10¹⁰ | 45 minutes |
| 0.005 to 0.5 m (Type C) | 1.3 × 10²⁰ | about 700,000 years |
