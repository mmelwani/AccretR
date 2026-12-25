# Number or mass fractions in `material_prob`

`material_prob` sets how much of each material a body receives. The argument `material_prob_type` states whether these fractions count particles (`"number"`, the default) or mass (`"mass"`). The two differ because a particle of a dense material adds more mass than a particle of the same size made of a light one.

## Equation

To make material j supply the mass fraction wⱼ, the code picks it with probability

pⱼ = (wⱼ/ρⱼ) / Σ (wₖ/ρₖ)

where ρ is the particle density in kg/m³ from `AccretR_materials.csv`. With `"number"`, the code uses `material_prob` unchanged. The equation follows from mass = density × volume and has no range limit.

## Limits

- The mass fractions are averages over many particles. A single body differs from them by chance, and runaway growth, with few particles, gives the largest differences.
- `material-mixes.md` describes fractions that differ between bodies.
- Particle size must not depend on material, which is true for every `particle_radius_fn`, because it receives only the radius of the body.

## Effect on the 2021 recipe

For many particles, the hydrogen of the mix gives the maximal water by hand. The other columns are means ± standard deviations over bodies, with seed 2021.

| `material_prob_type` | Weight of each material | Maximal water by hand (wt. %) | Runaway growth, 300 bodies | 100 km particles, 20 bodies |
|---|---|---|---|---|
| `"number"` | probability × density | 3.548 | 3.55 ± 0.62 | 3.57 ± 0.07 |
| `"mass"` | probability | 3.978 | 3.97 ± 0.74 | 3.98 ± 0.10 |

The default mix of ice and CI chondrite, `c(0.5, 0.5)`, is 36.9% ice by mass with `"number"` and 50% with `"mass"`.
