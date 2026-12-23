# The 2021 Europa recipe

`AccretR(recipe = "Europa2021")` runs the model behind the 3.5 ± 0.6 wt. % maximal water in Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143. The change adds no equation and alters no result.

## Settings

| Setting | Value | Source |
|---|---|---|
| Materials and `material_prob` | CI 6.94e-3, CM 1.73, CV 2.78, comet 67P 6.94e-3, CO 1.93, CK 2.78, CR 1.42 | 1/(distance from Jupiter in AU)², from the Supporting Information of the paper. Chondrite distances are from Desch et al. (2018), https://doi.org/10.3847/1538-4365/aad95f |
| `material_prob_type` | `"number"` | Behavior of the original code |
| `seed_radius_m` | 10 | June 2020 version of the code, commit 785c4c7 |
| `particle_radius_fn` | Runaway growth, 0.1 to 0.5 times the radius of the body | Same commit |

Text S1 of the Supporting Information describes pebbles of 0.005 to 0.5 m instead. Runaway growth reproduces the published ± 0.6 wt. %. Small particles average out, and already at 100 km the spread is only 0.07 wt. %.

The comet fraction of 6.94e-3 is 1/12², the 15 AU end of the 15 to 30 AU range in Text S1. The June 2020 code tried to draw it from the range with `sample(6.94e-3:1.37e-3, 1, replace=T)`, but that R sequence contains only 6.94e-3, so the value never varied. The effect is negligible, because the comet is about 0.01% of the mix by mass.

## Limits

- The spread of ± 0.6 wt. % comes from the small number of particles per body. It does not include the uncertainty of the compositions or fractions.
- The recipe uses the comet composition of v2.0.0, stored as `Comet_67P_2021`.

## Expected results, set before the code was written

- The recipe gives the same numbers as the same settings passed as arguments, for the same seed.
- 300 bodies give 3.57 ± 0.21 wt. % maximal water with a standard deviation of 0.63 ± 0.15 wt. %, the limits already used by the test of this recipe.
- An argument in the call replaces the value in the recipe.

## Measured results

With R 4.3.3 and seed 2021, 300 bodies give 3.55 ± 0.62 wt. % maximal water. The published value is 3.5 ± 0.6 wt. %.
