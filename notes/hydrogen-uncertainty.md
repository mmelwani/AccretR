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
| CV | 0.281 | 0.030 to 0.281 | Uniform | Low: mean of two Allende samples in Braukmüller et al. (2018), Table 1. High: Lodders (2021) |
| CK | 0.285 | 0 to 0.48 | Uniform | Low: ALH 85002 in Braukmüller et al. (2018), Table 1. High: Lodders (2021) |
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
| Fixed fractions of the 2021 model | Varies | 3.40 | 3.39 ± 0.45 | 2.53 to 4.25 |
| Distance rule with a width of 0.2 | Varies | 3.36 | 3.37 ± 0.66 | 2.10 to 4.65 |
| Any mix of six chondrites | Varies | 5.93 | 6.20 ± 2.21 | 2.68 to 11.14 |

The uncertain hydrogen hardly changes the median of the 2021 mix, but it makes the 95% range about eight times as wide.

## Hand calculations

These values were calculated independently of the code. The tests compare its results with them.

One draw: changing CM from 1.152 to 1.000 wt. % hydrogen gives x = -1.4916 g, 41.786 wt. % oxygen (from 42.487) and 2.359 wt. % carbon (from 2.324).

Pure materials: the maximal water is 8.9365 × h. A uniform distribution from a to b has the mean (a + b)/2 and the standard deviation (b - a)/√12.

| | CI | CM | CV | CO | CK | CR |
|---|---|---|---|---|---|---|
| Mean water (wt. %) | 16.559 | 10.295 | 1.390 | 2.886 | 2.145 | 3.762 |
| Standard deviation (wt. %) | 1.528 | 0.214 | 0.648 | 1.151 | 1.238 | 0.777 |
| Mass fraction f in the 2021 mix (%) | 0.04 | 12.83 | 26.93 | 19.52 | 26.29 | 14.39 |
| f × standard deviation (wt. %) | 0.001 | 0.028 | 0.174 | 0.225 | 0.326 | 0.112 |

The mean of the 2021 mix, with 0.01% comet, is 3.374 wt. %. The standard deviation is the square root of the sum of the squares in the last row, 0.447 wt. %. CK causes 53% of the variance (the square of the standard deviation), CO 25%, CV 15% and CR 6%.

## Limits

- **The uniform distribution is an assumption.** The two published values for each of CO, CV and CK do not show how likely the values between them are.
- **The average hydrogen of CO, CV and CK differs from the default value**, because the default is not in the middle of the range. This changes the mean water of the 2021 mix by +0.39 wt. % for CO, -0.30 for CV and -0.11 for CK. These changes nearly cancel, so the mean stays near 3.4 wt. %. That is a coincidence of the chosen ranges, and other mixes can have a different mean than with fixed hydrogen.
- **The low values of CV and CK are water and not total hydrogen.** [Braukmüller et al. (2018)](https://doi.org/10.1016/j.gca.2018.07.023) measured the water released from 5 mg samples heated to 1100 °C. Hydrogen in organic matter may be missing, so the total hydrogen may be higher. Two samples of the CV chondrite Allende gave 0.08 and 0.45 wt. % water, and their mean of 0.265 wt. % contains 0.030 wt. % hydrogen. The CK chondrite ALH 85002 had no detectable water.
- **The high CO value comes from one meteorite.** Alexander et al. (2012) selected ALH 77307 because it is the most primitive CO chondrite, and more heated ones contain much less hydrogen. It was found in Antarctica, where weathering may have changed its hydrogen.
- **A higher value for the same meteorite is not used.** Braukmüller et al. (2018) measured 6.36 wt. % water in ALH 77307, which contains 0.71 wt. % hydrogen. The total hydrogen of a sample should be at least as high as the hydrogen in its water, so this does not agree with the 0.546 wt. % total hydrogen of Alexander et al. (2012). The reason is unknown. The range uses 0.546 because it is a measurement of hydrogen itself. Water taken up on Earth can only raise a measured value, so a high value from an Antarctic meteorite is less certain than a low one.
- **The CI value is higher than another measurement.** Alexander et al. (2012) found 1.55 ± 0.02 wt. % in Orgueil and Ivuna. CI is 0.04% of the mass of the 2021 mix, so the difference hardly matters there. It matters in mixes with much CI.
- **The CM and CR uncertainties are those of the group average.** The standard deviation between meteorites is larger, 0.146 wt. % for CM and 0.288 wt. % for CR. It would be the better choice for a body made of material like a single meteorite.
- **CR hydrogen was measured without coarse metal.** Alexander et al. (2012) removed it from the CR samples with a magnet, so the hydrogen of whole CR chondrites is probably lower than in Table S1. Only the uncertainty comes from that table. The default value is from Lodders (2021).
- **Only hydrogen varies.** Lodders (2021), the source for five of the six chondrite groups, gives no uncertainty for each of the other elements. Each material varies independently.
- **All added or removed hydrogen is in water.** Some hydrogen of chondrites is in organic matter, which would change carbon instead of oxygen. The maximal water depends on hydrogen alone in these mixes, so the assumption affects only the other elements.
- **Density and heat capacity do not change** with the hydrogen of a material.
