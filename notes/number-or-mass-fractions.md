# Number or mass fractions in `material_prob`

The new argument `material_prob_type` states whether `material_prob` gives fractions of the number of particles or of the accreted mass. The default, `"number"`, is what v2.0.0 did, so no existing result changes.

## Equation

Particle size does not depend on material, so a dense material adds more mass per particle than a light one. To make material j supply the mass fraction wⱼ, the code picks it with probability

pⱼ = (wⱼ/ρⱼ) / Σ (wₖ/ρₖ)

where ρ is the particle density in kg/m³ from `AccretR.R`. With `"number"`, the code uses `material_prob` unchanged. The equation follows from mass = density × volume and has no range limit.

## Limits

- The mass fractions are averages over many particles. A single body differs from them by chance, and runaway growth, with few particles, gives the largest differences.
- Particle size must not depend on material, which is true for every `particle_radius_fn`, because it receives only the radius of the body.

## Expected results, set before the code was written

For many particles, the hydrogen of the mix gives the maximal water of the 2021 Europa recipe:

| `material_prob_type` | Weight of each material | Maximal water (wt. %) |
|---|---|---|
| `"number"` | probability × density | 3.548 |
| `"mass"` | probability | 3.978 |

The test builds 20 bodies from 100 km particles. A separate v2.0.0 run gave a standard deviation of 0.07 wt. % for this particle size, so the mean must be within four standard errors, 4 × 0.07/√20 = 0.063 wt. %.

The default mix of ice and CI chondrite, `c(0.5, 0.5)`, is 36.9% ice by mass with `"number"` and 50% with `"mass"`.

## Measured results

These results are for maximal water in wt. %, with R 4.3.3 and seed 2021. Values are means ± standard deviations over bodies.

| Particles | Bodies | `"number"` | `"mass"` |
|---|---|---|---|
| Runaway growth | 300 | 3.55 ± 0.62 | 3.97 ± 0.74 |
| 100 km | 20 | 3.57 ± 0.07 | 3.98 ± 0.10 |

The standard deviation with `"mass"` is larger than the 0.07 assumed for the test limit, so that test is stricter than four standard errors.
