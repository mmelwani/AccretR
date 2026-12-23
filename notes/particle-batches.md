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

## Measured results

These results are from R 4.3.3. Every check in the first table passes.

- The 2021 recipe gives 3.55 ± 0.62 wt. % maximal water, and its means agree with those before the change.
- All seven v2.0.0 reference cases match.
- With 10 km particles, 100 bodies give 3.5480 ± 0.0025 wt. % maximal water.

| 100 bodies each | 30 km particles, earlier loop | 30 km particles, batches | 0.02 to 0.04 times the radius, one by one | 0.02 to 0.04 times the radius, batches |
|---|---|---|---|---|
| Maximal water (wt. %) | 3.5473 ± 0.0135 | 3.5486 ± 0.0118 | 3.5448 ± 0.0148 | 3.5511 ± 0.0154 |
| Number of particles | 117,922 ± 260 | 117,987 ± 252 | 334,764 ± 4,680 | 335,228 ± 4,610 |
| Final radius above 1,560,800 m (m) | 3 ± 2.3 | 3 ± 2.6 | 9 ± 7.0 | 10 ± 6.8 |
| Accretion energy (10²⁸ J) | 5.81402 ± 0.00005 | 5.81404 ± 0.00005 | 5.81417 ± 0.00015 | 5.81419 ± 0.00014 |
| Surface temperature (K) | 2059.94 ± 0.09 | 2059.92 ± 0.09 | 2059.97 ± 0.11 | 2059.93 ± 0.11 |
| Largest difference of means, in standard errors | | 1.8 | | 3.0 |
| Ratios of standard deviations | | 0.86 to 1.11 | | 0.89 to 1.19 |

The difference of 3.0 standard errors, for hydrogen and maximal water, is within the limit of 4 but large enough to need a second check. The expected maximal water is 3.5480 wt. % for any particle size. In new runs with other seeds, 600 bodies in batches gave 3.5475 ± 0.0006 (standard error) and 200 bodies one by one gave 3.5484 ± 0.0010. Both agree with the expected value, so the difference is a chance result.

### Time

The runs used 3 workers on a machine with 4 processor cores. Times include starting the workers and saving the figures.

| Run | Particles per body | Before (s) | After (s) |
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
