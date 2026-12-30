# What makes the maximal water of Europa uncertain

The maximal water of Europa depends on the fractions of the materials, on their hydrogen, and on chance if few particles build the body. This note compares the spread that each source causes, first alone and then together.

## Results

Maximal water in wt. %, for 2,000 bodies with the current compositions and seed 2021. The 95% range runs from the 2.5th to the 97.5th percentile. Every row has particles of 50 to 150 km except those with runaway growth, in which the radius of a particle is 0.1 to 0.5 times that of the body. `europa-water-spread.R` prints the table.

| Source of the spread | Mean ± standard deviation | 95% range |
|---|---|---|
| **Fractions of the 2021 model** | | |
| Particles of 50 to 150 km | 2.75 ± 0.06 | 2.63 to 2.88 |
| Particles from runaway growth | 2.77 ± 0.54 | 1.84 to 3.92 |
| Distances | 2.74 ± 0.50 | 1.89 to 3.87 |
| Hydrogen | 2.78 ± 0.33 | 2.14 to 3.42 |
| Distances and hydrogen | 2.79 ± 0.53 | 1.83 to 3.90 |
| Distances, hydrogen and runaway growth | 2.77 ± 0.74 | 1.49 to 4.34 |
| **Any mix of the six chondrites** | | |
| Any mix | 5.71 ± 2.31 | 2.03 to 10.74 |
| Any mix and hydrogen | 5.00 ± 1.80 | 2.11 to 9.10 |
| Any mix, hydrogen and runaway growth | 5.04 ± 1.93 | 1.97 to 9.47 |

- **The mix matters most.** If any mix of the chondrites is allowed, the standard deviation is more than four times that from the distances and about seven times that from the hydrogen, and the mean is about twice as high.
- **With the 2021 rule, runaway growth and the distances matter more than the hydrogen.** Runaway growth and the distances each cause a standard deviation of about 0.5 wt. %, and the hydrogen causes 0.3 wt. %. Together they give 0.74 wt. %.
- **If any mix is allowed, the uncertain hydrogen lowers the water and its spread.** The mean drops from 5.71 to 5.00 wt. % and the standard deviation from 2.31 to 1.80 wt. %. CI and CM, the wettest groups, are on average drier than their default values, because these are the highest of their ranges. The groups therefore differ less from each other.

The upper and the lower part of the table answer different questions. The upper part assumes that the fractions follow 1/(distance from Jupiter)², and the lower part assumes nothing about them. Their ranges must not be added together.

## Check by hand

Independent sources add approximately as the square root of the sum of squares. Distances and hydrogen give √(0.50² + 0.33²) = 0.60 wt. %, and with runaway growth √(0.50² + 0.33² + 0.54²) = 0.81 wt. %. The table has 0.53 and 0.74 wt. %. The main reason for the difference is that CM causes most of the spread from the distances, and CM is on average drier when its hydrogen varies.

For distances and hydrogen, an independent calculation with a million draws and no particles gives 0.55 wt. %. Runs with five other seeds give 0.55 to 0.56 wt. %, so the 0.53 in the table is low by chance.

## Limits

- The spread from the distances depends on their width of 0.2, which is an example and not a published value. `material-mixes.md` gives the results for other widths.
- The ranges of hydrogen in CI, CM, CV, CO and CK chondrites are assumptions, as described in `hydrogen-uncertainty.md`.
- The comet is in the upper part of the table only. Its fraction there is 0.01% by mass. A mix with more comet or ice would contain much more water.
- Uncertainties that are not included are those of elements other than hydrogen, the density of the materials, and the 1/d² rule itself.
- These values are for the current compositions. The published 3.5 ± 0.6 wt. % is for the 2021 compositions with runaway growth, and its spread comes from the particles alone.
