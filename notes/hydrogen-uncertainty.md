# Hydrogen that differs between bodies

Hydrogen sets the maximal water of a body, but the hydrogen of some meteorite groups is poorly known. For example, published values for CO chondrites differ by more than a factor of five. With `vary_hydrogen = TRUE`, every body gets its own hydrogen in each material, drawn at random from the uncertainty. The spread between bodies then shows how much the uncertain hydrogen matters. The default is `FALSE`.

## Uncertainties

All values are in wt. % hydrogen. The data file `AccretR_materials.csv` has the same numbers.

| Material | Default value | Uncertainty | Distribution | Source of the uncertainty |
|---|---|---|---|---|
| CI | 1.853 | ± 0.171 | Normal | Lodders et al. (2025), Table 4 |
| CM | 1.152 | ± 0.024 | Normal | Alexander et al. (2012), Table S1, standard error |
| CR | 0.421 | ± 0.087 | Normal | Alexander et al. (2012), Table S1, standard error |
| CO | 0.100 | 0.100 to 0.546 | Uniform | Low: Lodders (2021). High: ALH 77307 in Alexander et al. (2012), Table S1 |
| CV | 0.281 | 0.225 to 0.281 | Uniform | Low: Kaba in Alexander et al. (2012), Table S1. High: Lodders (2021) |
| CK | 0.285 | 0.11 to 0.48 | Uniform | Low: Altunayar-Unsalan and Unsalan (2022). High: Lodders (2021) |
| Ryugu | 1.036 | ± 0.0043 | Normal | Yokoyama et al. (2025), Table 1 |
| Bennu | 0.918 | ± 0.0303 | Normal | Wang et al. (2027), Table 7 |

The ± values are 1 sigma. In a uniform distribution, any value in the range is equally likely. Comets, water ice and the compositions of the 2021 model have no uncertainty in the data file, so their hydrogen stays fixed.

The standard errors were calculated from [Alexander et al. (2012)](https://doi.org/10.1126/science.1223474), Table S1, as the standard deviation divided by the square root of the number of values:

- **CM:** 0.1455/√37 = 0.024. The average is 1.156 wt. %. Meteorites that were paired, which means that they probably fell as one, count as one value, their average. Heated and possibly heated samples are left out, and so are Bells and Essebi, whose link to the CM group is questioned.
- **CR:** 0.2885/√11 = 0.087. The average is 0.548 wt. %. The 11 meteorites include GRO 95577 (1.288 wt. %) and Al Rais (0.893 wt. %), which contain much more hydrogen than the others. Without these two, the average is 0.428 wt. %, close to the default value.

## Equations

The hydrogen of a material changes because water is added or removed. To change the hydrogen from H to h, the water added to 100 g of the material is

x = 100 (h - H)/(w - h)

where w = 11.190 wt. % is the hydrogen in water, and H and h are in wt. %. A negative x means that water is removed. The new concentrations are

- hydrogen: (H + x w/100)/(1 + x/100), which equals h
- oxygen: (O + x (1 - w/100))/(1 + x/100)
- every other element: c/(1 + x/100)

The total stays the same. The equations apply to any material with less hydrogen than water. AccretR stops with an error if the material has too little oxygen for the water that would be removed.

One value is drawn for each material and body, and not for each particle. The value stands for the unknown average of the material, so it must be the same for all its particles. A draw from a normal distribution that is not above zero is repeated.

The values are drawn after the last particle of a body, from the random number stream of that body. A run with `seed` therefore gives the same result for any number of `cores`, and it has the same particles with and without `vary_hydrogen`.

## Results for Europa

Maximal water in wt. %, for 2,000 bodies of 50 to 150 km particles, with seed 2021. The first three rows have the six chondrites and the ice-rich comet, with the current compositions and the distances in `material-mixes.md`. The 95% range runs from the 2.5th to the 97.5th percentile.

| Mix | Hydrogen | Median | Mean ± standard deviation | 95% range |
|---|---|---|---|---|
| Fixed fractions of the 2021 model | Fixed | 3.39 | 3.39 ± 0.06 | 3.28 to 3.50 |
| Fixed fractions of the 2021 model | Varies | 3.75 | 3.75 ± 0.36 | 3.08 to 4.44 |
| Distance rule with a width of 0.2 | Varies | 3.71 | 3.73 ± 0.56 | 2.71 to 4.87 |
| Any mix of six chondrites | Varies | 6.16 | 6.42 ± 2.14 | 3.07 to 11.25 |

The higher median is not a new best estimate. It rises because the default value of CO is at the low end of its range, so every draw adds hydrogen.

## Hand calculations

These values were calculated independently of the code. The tests compare its results with them.

One draw: changing CM from 1.152 to 1.000 wt. % hydrogen gives x = -1.4916 g, 41.786 wt. % oxygen (from 42.487) and 2.359 wt. % carbon (from 2.324).

Pure materials: the maximal water is 8.9365 × h. A uniform distribution from a to b has the mean (a + b)/2 and the standard deviation (b - a)/√12.

| | CI | CM | CV | CO | CK | CR |
|---|---|---|---|---|---|---|
| Mean water (wt. %) | 16.559 | 10.295 | 2.261 | 2.886 | 2.636 | 3.762 |
| Standard deviation (wt. %) | 1.528 | 0.214 | 0.144 | 1.151 | 0.955 | 0.777 |
| Mass fraction f in the 2021 mix (%) | 0.04 | 12.83 | 26.93 | 19.52 | 26.29 | 14.39 |
| f × standard deviation (wt. %) | 0.001 | 0.028 | 0.039 | 0.225 | 0.251 | 0.112 |

The mean of the 2021 mix, with 0.01% comet, is 3.738 wt. %. The standard deviation is the square root of the sum of the squares in the last row, 0.358 wt. %. CK and CO cause 88% of the variance (the square of the standard deviation), and CR causes 10%.

## Limits

- **The uniform distribution is an assumption.** The two published values for each of CO, CV and CK do not show how likely the values between them are.
- **The CO and CV ranges extend to one side of the default value.** This raises the median of the 2021 mix from 3.39 to 3.73 wt. % without particle scatter. The increase results from the assumption.
- **The high CO value and the low CV value come from one meteorite each.** Alexander et al. (2012) selected ALH 77307 and Kaba because they are the most primitive of their groups. More heated members contain much less hydrogen. ALH 77307 was found in Antarctica, where weathering may have changed its hydrogen.
- **Some meteorites are outside the ranges of CO, CV and CK.** [Braukmüller et al. (2018)](https://doi.org/10.1016/j.gca.2018.07.023), Table 1, measured water by heating samples to 1100 °C. Two samples of the CV chondrite Allende gave 0.08 and 0.45 wt. % water, which is 0.01 and 0.05 wt. % hydrogen, and the CK chondrite ALH 85002 had no detectable water. ALH 77307 gave 6.36 wt. % water, or 0.71 wt. % hydrogen, which is more than the 0.546 wt. % of Alexander et al. (2012) for the same meteorite.
- **Alexander et al. (2012) did not measure CK chondrites.** Their range is from the two sources in `chondrite-compositions.md`.
- **The CI value is higher than another measurement.** Alexander et al. (2012) found 1.55 ± 0.02 wt. % in Orgueil and Ivuna. CI is 0.04% of the mass of the 2021 mix, so the difference hardly matters there. It matters in mixes with much CI.
- **The CM and CR uncertainties are those of the group average.** The standard deviation between meteorites is larger, 0.146 wt. % for CM and 0.288 wt. % for CR. It would be the better choice for a body made of material like a single meteorite.
- **CR hydrogen was measured without coarse metal.** Alexander et al. (2012) removed it from the CR samples with a magnet, so the hydrogen of whole CR chondrites is probably lower than in Table S1. Only the uncertainty comes from that table. The default value is from Lodders (2021).
- **Only hydrogen varies.** Lodders (2021), the source for five of the six chondrite groups, gives no uncertainty for each of the other elements. Each material varies independently.
- **All added or removed hydrogen is in water.** Some hydrogen of chondrites is in organic matter, which would change carbon instead of oxygen. The maximal water depends on hydrogen alone in these mixes, so the assumption affects only the other elements.
- **Density and heat capacity do not change** with the hydrogen of a material.
