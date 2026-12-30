# Chondrite compositions

AccretR builds bodies from six groups of carbonaceous chondrites: CI, CM, CV, CO, CK and CR. This note gives the source of each composition and heat capacity, and what is uncertain about them. The recipe `"Europa2021"` uses the older compositions of the published model.

## Equation

w_i = 100 × c_i / Σ c_j

c_i is the published concentration of element i by mass, and the sum runs over the 17 elements that AccretR tracks. The result is in wt. % and rounded to 0.001. The published concentrations of the 17 elements add up to between 99.8 and 100.4 wt. %, so the scaling changes them by less than 0.4%.

A standard deviation is multiplied by the same factor, 100 / Σ c_j. The factor is treated as exact, so correlations between elements are not included.

## Sources

| Values | Source |
|---|---|
| CI, all elements and 1-sigma uncertainties | [Lodders et al. (2025)](https://doi.org/10.1007/s11214-025-01146-w), Table 4. Its chlorine, 717 ± 110 ppm, comes from [Lodders and Fegley (2023)](https://arxiv.org/abs/2301.03674) |
| CM, CV, CO, CK and CR, all elements except those below | [Lodders (2021)](https://doi.org/10.1007/s11214-021-00825-8), Table 1 |
| CM and CR chlorine, 190 and 70 ppm | [Clay et al. (2017)](https://doi.org/10.1038/nature24625). Means of Murchison and Murray (CM), and of EET 92159 and GRA 06100 (CR), rounded |
| CK hydrogen, 0.013 wt. % | [Vacher et al. (2020)](https://doi.org/10.1016/j.gca.2020.05.007), Table 1, the CK chondrite Karoonda. The other 16 elements add up to 99.987 wt. % |

## Values

All values are in wt. %.

| Element | CI | CI, 1 sigma | CM | CV | CO | CK | CR |
|---|---|---|---|---|---|---|---|
| H | 1.853 | 0.171 | 1.152 | 0.281 | 0.100 | 0.013 | 0.421 |
| C | 3.768 | 0.658 | 2.324 | 0.491 | 0.491 | 0.101 | 1.262 |
| Mg | 9.525 | 0.299 | 11.922 | 14.729 | 14.527 | 14.695 | 13.691 |
| Al | 0.844 | 0.048 | 1.142 | 1.693 | 1.403 | 1.540 | 1.192 |
| Si | 10.621 | 0.399 | 13.224 | 15.932 | 15.830 | 15.903 | 15.023 |
| S | 5.161 | 0.458 | 3.005 | 2.124 | 2.184 | 1.610 | 1.602 |
| Ca | 0.911 | 0.055 | 1.202 | 1.804 | 1.573 | 1.641 | 1.342 |
| Fe | 18.433 | 0.598 | 21.138 | 23.647 | 24.847 | 23.653 | 23.806 |
| O | 46.401 | 0.797 | 42.487 | 36.853 | 36.489 | 38.509 | 39.329 |
| Na | 0.494 | 0.051 | 0.401 | 0.341 | 0.406 | 0.322 | 0.250 |
| K | 0.054 | 0.004 | 0.041 | 0.031 | 0.036 | 0.035 | 0.031 |
| Cl | 0.071 | 0.011 | 0.019 | 0.028 | 0.029 | 0.023 | 0.007 |
| N | 0.196 | 0.097 | 0.112 | 0.026 | 0.037 | 0.006 | 0.060 |
| Ni | 1.114 | 0.030 | 1.252 | 1.403 | 1.413 | 1.329 | 1.362 |
| Cr | 0.261 | 0.012 | 0.310 | 0.361 | 0.356 | 0.364 | 0.365 |
| Mn | 0.193 | 0.015 | 0.170 | 0.147 | 0.164 | 0.145 | 0.173 |
| P | 0.099 | 0.009 | 0.098 | 0.110 | 0.115 | 0.111 | 0.084 |

## Limits

- **CK hydrogen is unsettled.** The two CK chondrites that were seen to fall contain about 0.01 wt. %. The highest measurement, 0.114 wt. %, is from the rusted desert find Northwest Africa 4964, reported by [Altunayar-Unsalan and Unsalan (2022)](https://doi.org/10.1007/s10765-022-03064-3). Lodders (2021), Table 1, lists 0.48 wt. % without naming samples. In the seven-material mix of the 2021 recipe, with the current compositions, the maximal water is 2.75 wt. % with 0.013, 2.99 with 0.114 and 3.85 with 0.48. CK chondrites were heated in their parent body, so the material that formed them may have been wetter. `hydrogen-uncertainty.md` lists the measurements.
- **CI hydrogen may include terrestrial water.** [Yokoyama et al. (2023)](https://doi.org/10.1126/science.abn7850) measured 0.94 ± 0.05 wt. % in samples returned from the asteroid Ryugu, and 1.59 ± 0.08 wt. % in the CI chondrite Ivuna. They suggest that Ryugu lost interlayer water to space, so 0.94 is a lower limit for CI material before that loss. Vacher et al. (2020) measured almost the same, 0.930 and 0.963 wt. %, in two CI chondrites after heating them to 120 °C. `hydrogen-uncertainty.md` compares the measurements.
- **CR chlorine rests on two Antarctic finds.** Lodders (2021) gives no chlorine for CR.
- **CM chlorine differs between sources.** Lodders (2021) gives 470 ppm, and Clay et al. (2017) give 190 ppm.
- **CI chlorine differs between sources.** Clay et al. (2017) measured 115 ± 36 ppm in Orgueil, which Lodders and Fegley (2023) exclude from their average because it seems to be an analytical artifact.
- Lodders (2021) gives no uncertainty for each element in CM, CV, CO, CK and CR, so those stay blank, except for the hydrogen of CR. The paper states that typical uncertainties are below 10%, and considerably larger for elements such as C, N and the halogens.
- The CI nitrogen uncertainty is from Table 4 (970 ppm). The text of the same paper gives 447 ppm.
- AccretR uses the uncertainties of hydrogen only, and only with `vary_hydrogen = TRUE`. `hydrogen-uncertainty.md` gives their sources and limits.

## Heat capacities

Every chondrite has a heat capacity of 500 J/(kg K). The primary papers support 500 as a rounded average over 77 to 300 K for CV, CO and CR. For CM it is about 10% too low, and CK and CI have no measurement in these papers.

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

## Published values of the 2021 recipe

The six chondrite compositions of the 2021 model are in `AccretR_materials.csv` as CI_2021, CM_2021, CV_2021, CO_2021, CK_2021 and CR_2021. Only the recipe `"Europa2021"` uses them.

## Effect on Europa

The seven-material mix of the 2021 recipe gives 3.55 ± 0.62 wt. % maximal water with the 2021 compositions, and 2.77 ± 0.55 wt. % with the current ones (300 bodies, seed 2021).
