# Chondrite compositions

The default compositions of CI, CM, CV, CO, CK and CR now come from Lodders et al. (2025) and Lodders (2021). Densities, heat capacities, water ice and comet 67P are unchanged. The recipe `"Europa2021"` keeps the compositions of the published model.

This note describes the values scaled over 13 elements. The file now has 17 elements, as described in `nickel-chromium-manganese-phosphorus.md`, so each value is 1.6 to 2.0% lower there, except CK hydrogen.

## Equation

w_i = 100 × c_i / Σ c_j

c_i is the published concentration of element i by mass, and the sum runs over the 13 elements that AccretR tracks. The result is in wt. % of those 13 elements, rounded to 0.001. The 13 elements add up to between 97.8 and 98.7 wt. % in the published tables. Ni, Cr, Mn and P, which AccretR does not track, add another 1.7 to 2.0 wt. %.

A standard deviation is multiplied by the same factor, 100 / Σ c_j. The factor is treated as exact, so correlations between elements are not included.

## Sources

| Values | Source |
|---|---|
| CI, all elements and 1-sigma uncertainties | [Lodders et al. (2025)](https://doi.org/10.1007/s11214-025-01146-w), Table 4. Its chlorine, 717 ± 110 ppm, comes from [Lodders and Fegley (2023)](https://arxiv.org/abs/2301.03674) |
| CM, CV, CO, CK and CR, all elements except those below | [Lodders (2021)](https://doi.org/10.1007/s11214-021-00825-8), Table 1 |
| CM and CR chlorine, 190 and 70 ppm | [Clay et al. (2017)](https://doi.org/10.1038/nature24625). Means of Murchison and Murray (CM), and of EET 92159 and GRA 06100 (CR), rounded |
| CK hydrogen, 0.285 wt. % | Kept from v2.0.0, which used the CV value. The other 12 elements add up to 99.715 wt. % |

## Values

All values are in wt. %.

| Element | CI | CI, 1 sigma | CM | CV | CO | CK | CR |
|---|---|---|---|---|---|---|---|
| H | 1.884 | 0.174 | 1.174 | 0.286 | 0.102 | 0.285 | 0.429 |
| C | 3.831 | 0.669 | 2.368 | 0.501 | 0.501 | 0.102 | 1.287 |
| Mg | 9.687 | 0.304 | 12.144 | 15.033 | 14.831 | 14.946 | 13.968 |
| Al | 0.858 | 0.049 | 1.163 | 1.728 | 1.432 | 1.566 | 1.216 |
| Si | 10.801 | 0.405 | 13.470 | 16.260 | 16.161 | 16.175 | 15.327 |
| S | 5.249 | 0.466 | 3.061 | 2.168 | 2.230 | 1.638 | 1.635 |
| Ca | 0.927 | 0.056 | 1.225 | 1.841 | 1.606 | 1.669 | 1.369 |
| Fe | 18.745 | 0.608 | 21.532 | 24.135 | 25.366 | 24.058 | 24.288 |
| O | 47.187 | 0.811 | 43.279 | 37.613 | 37.252 | 39.168 | 40.125 |
| Na | 0.503 | 0.052 | 0.408 | 0.348 | 0.414 | 0.328 | 0.255 |
| K | 0.055 | 0.004 | 0.042 | 0.032 | 0.037 | 0.036 | 0.032 |
| Cl | 0.073 | 0.011 | 0.019 | 0.029 | 0.030 | 0.024 | 0.007 |
| N | 0.199 | 0.098 | 0.114 | 0.027 | 0.038 | 0.006 | 0.061 |

## Limits

- **CK hydrogen is unsettled.** Published values range from 0.11 to 0.48 wt. %. The low value is from heating the find Northwest Africa 4964, reported by [Altunayar-Unsalan and Unsalan (2022)](https://doi.org/10.1007/s10765-022-03064-3). The high value is from Lodders (2021), Table 1, and becomes 0.49 wt. % after scaling to 13 elements. In the seven-material mix of the 2021 recipe, hydrogen from 0.11 to 0.49 wt. % changes the maximal water from 3.04 to 3.93 wt. %.
- **CI hydrogen may include terrestrial water.** [Yokoyama et al. (2023)](https://doi.org/10.1126/science.abn7850) measured 0.94 ± 0.05 wt. % in samples returned from the asteroid Ryugu, and 1.59 ± 0.08 wt. % in the CI chondrite Ivuna. They suggest that Ryugu lost interlayer water to space, so 0.94 is a lower limit for CI material before that loss.
- **CR chlorine rests on two Antarctic finds.** Lodders (2021) gives no chlorine for CR.
- **CM chlorine differs between sources.** Lodders (2021) gives 470 ppm, and Clay et al. (2017) give 190 ppm.
- **CI chlorine differs between sources.** Clay et al. (2017) measured 115 ± 36 ppm in Orgueil, which Lodders and Fegley (2023) exclude from their average because it seems to be an analytical artifact.
- Lodders (2021) gives no uncertainty for each element in CM, CV, CO, CK and CR, so those stay blank. The paper states that typical uncertainties are below 10%, and considerably larger for elements such as C, N and the halogens.
- The CI nitrogen uncertainty is from Table 4 (970 ppm). The text of the same paper gives 447 ppm.
- AccretR does not use the uncertainties yet.

## Heat capacities

Every chondrite keeps the v2.0.0 heat capacity of 500 J/(kg K). Only the cited sources change, because v2.0.0 cited a compilation, Ostrowski and Bryson (2019). The primary papers support 500 as a rounded average over 77 to 300 K for CV, CO and CR. For CM it is about 10% too low, and CK and CI have no measurement in these papers.

| Material | Published value, J/(kg K) | Source |
|---|---|---|
| CV | 511 ± 26, two meteorites | [Consolmagno et al. (2013)](https://doi.org/10.1016/j.pss.2013.07.009), Table 1c, average over 77 to 300 K |
| CO | 501 ± 12, two meteorites | Same table |
| CR | 535 ± 12, one meteorite | Same table |
| CM | 475 to 595, mean 550, five meteorites | [Opeil et al. (2020)](https://doi.org/10.1111/maps.13556), fits in Table 3, averaged here over 77 to 300 K |
| CK | 500 at 200 K, assumed | [Opeil et al. (2010)](https://doi.org/10.1016/j.icarus.2010.01.021), Table 2 |
| CI | None in these papers | 500 is assumed |

Consolmagno et al. (2013) call their results preliminary.

Opeil et al. (2010) adapted the CK value from [Yomogida and Matsui (1983)](https://doi.org/10.1029/JB088iB11p09513), but do not explain the step to 500. Yomogida and Matsui give no heat capacity for a carbonaceous chondrite. Their values are calculated from the minerals of average H and L ordinary chondrites (Fig. 3).

The CM average is the integral of c(T) = G + H T + J T² + L T³ + M T⁴ from 77 to 300 K, divided by 223 K. By hand it is 594.7 for Cold Bokkeveld, 556.7 for Jbilet Winselwan, 569.9 for Murchison, 555.3 for Murray and 475.2 for NWA 7309.

Limits:

- **Heat capacity rises with temperature.** The CM fits give 163 to 211 J/(kg K) at 77 K, 534 to 664 at 200 K and 681 to 859 at 300 K. The temperature rise from impacts depends on the average from the disk temperature to the final temperature. From the default 30 K, the five CM fits average 334 J/(kg K) up to 200 K, 409 up to 250 K and 474 up to 300 K. The constant 500 therefore underestimates the temperature of colder bodies and overestimates that of bodies that become warmer than about 300 K. If the heat capacity stayed at its 300 K value above 300 K, the change would come between 290 and 437 K for the five meteorites, and at 323 K for their mean. A constant 800 J/(kg K) would make the rise 0.625 times as large.
- **The rise continues above 300 K.** The calculated values of Yomogida and Matsui (1983) increase up to at least 500 K. Dividing the conductivity in their Table 8 by the diffusivity and the bulk density gives about 550 J/(kg K) at 200 K, 720 at 300 K and 860 at 500 K for H chondrites, and 570, 760 and 910 for L chondrites.
- **The CI value is probably too low.** Consolmagno et al. (2013) expect meteorites rich in OH, such as CM and CI, to have a higher heat capacity than their CR sample.
- The heat capacity has no effect on the composition.

Expected result: no output changes, because no value changes. The `_2021` rows keep the source stated in v2.0.0.

## Published values of the 2021 recipe

The six chondrite compositions of v2.0.0 stay in `AccretR_materials.csv` as CI_2021, CM_2021, CV_2021, CO_2021, CK_2021 and CR_2021. Only the recipe `"Europa2021"` uses them.

## Expected results, set before the new values were entered

- The recipe `"Europa2021"` still gives 3.55 ± 0.62 wt. % maximal water with 300 bodies and seed 2021.
- All seven v2.0.0 reference runs still match, because they now name the v2.0.0 compositions explicitly. No quantity is dropped from the comparison.
- The elements of each material add up to 100 within 0.01 wt. %.
- By hand, the mass-weighted hydrogen of the 2021 mix gives 3.548 wt. % maximal water with the old compositions and 3.450 with the new ones, a change of -0.098. With one seed, both runs accrete the same particles, so the change is known better than either mean. The CM fraction causes most of the spread between bodies. Replacing the old CM hydrogen with the new value changes the maximal water by about a quarter as much per unit of CM as the CM fraction does itself, so the change per body has a standard deviation of about 0.62 / 4 = 0.15. The limit for 300 bodies is 4 × 0.15 / √300 = 0.035.
- Maximal water of each material, from H × 8.93648 (see `maximal-water.md`), in wt. %:

| | CI | CM | CV | CO | CK | CR |
|---|---|---|---|---|---|---|
| v2.0.0 | 17.927 | 12.761 | 2.565 | 0.634 | 2.547 | 2.851 |
| New | 16.836 | 10.491 | 2.556 | 0.912 | 2.547 | 3.834 |

## Measured results

These results are from R 4.3.3, for Europa with seed 2021 (first two rows, 300 bodies) or seed 1 (last row, 30 bodies).

| Mix | Maximal water, v2.0.0 compositions (wt. %) | Maximal water, new compositions (wt. %) |
|---|---|---|
| Recipe `"Europa2021"`, which keeps the v2.0.0 compositions | 3.55 ± 0.62 | does not apply |
| Same seven materials and fractions | 3.55 ± 0.62 | 3.46 ± 0.50 |
| CI, CM and comet 67P, as in the README example | 12.82 ± 0.02 | 10.56 ± 0.02 |

The change for the seven-material mix is -0.089, within the limit of -0.098 ± 0.035. All seven v2.0.0 reference runs match. The elements of each material add up to 100 within 0.001 wt. %. The mean surface temperature of the seven-material mix changes from 2105.2 to 2105.7 K.
