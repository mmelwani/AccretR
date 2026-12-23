# Particles in batches

Small particles are now drawn in batches, because R is much faster with one call for many numbers than with many calls for one. The equations for mass, radius, energy and temperature stay the same.

## Method

The mass M, radius R and energy E of the body are calculated after every particle i, as before:

Mᵢ = M₀ + Σ mₖ (k = 1 to i), Rᵢ from the growth track, E = Σ G Mᵢ mᵢ/Rᵢ

M₀ is the mass (kg) at the start of the batch and mₖ is the mass (kg) of particle k.

- The body stops at the first particle that reaches the termination radius. Later particles of the batch are dropped.
- `particle_radius_fn` gets the radius that the body has at the start of the batch. A batch also ends once it has added 0.1% to the mass of the body, so a particle size is never based on a mass that is more than 0.1% out of date.
- A batch has at least 20 particles, because smaller ones save no time. Particles are therefore accreted one by one until the body has more than about 20,000 particles. Runaway growth in the 2021 recipe needs about 350 and 100 km particles about 3,200, so both draw the same random numbers as before.
- The batch size depends only on particles that were accreted earlier, so it does not favor any size or material.
- The body keeps the mass of each material. Element masses and heat capacity are calculated from these after the last particle, which changes results only by rounding.

## Limits

- If the particle size does not depend on the radius of the body, batches add no approximation.
- If it does, the size is that of a slightly smaller body. With R ∝ M^0.306, 0.1% in mass is 0.03% in radius. For a size proportional to the radius, particles have at most 0.1% less mass, and the body needs at most 0.1% more particles.
- The limits of 0.1% and 20 particles control accuracy and speed. They are numerical settings with no physical meaning.

## Expected results, set before the comparisons were run

| Check | Expected |
|---|---|
| 2021 recipe, 300 bodies, seed 2021 | 3.55 ± 0.62 wt. % maximal water, unchanged, because no batches are used |
| Seven v2.0.0 reference cases | Match within 1e-9, for the same reason |
| Equal particles of one material, in batches and one by one | Same number of particles. Mass, radius and energy equal to within rounding |
| Equal particles with a size proportional to the radius of the body | Between 0 and 0.1% more particles in batches. Energy per kilogram within 0.1% |
| 2021 mix with 30 km particles, 100 bodies in batches and 100 one by one | See the limits below |
| 2021 mix with sizes of 0.02 to 0.04 times the radius of the body, 100 bodies each | See the limits below |
| 2021 mix with 10 km particles | Mean maximal water 3.548 wt. %, from `number-or-mass-fractions.md`. Standard deviation about 0.07 × 0.1^1.5 = 0.002 wt. % |

The two statistical comparisons cover the elements, maximal water, number of particles, final mass and radius, accretion energy and surface temperature.

- Means agree within 4√((s₁² + s₂²)/100), where s₁ and s₂ are the standard deviations over the bodies.
- The ratio of the standard deviations is within a factor of exp(4/√99) = 1.49.
- The final radius also shows whether a batch passes the termination radius by more than one particle does.
- For sizes that depend on the radius, a mean number of particles up to 0.1% higher is allowed in addition.
