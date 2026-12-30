# Hydrogen that differs between bodies

Hydrogen sets the maximal water of a body, but the hydrogen of some meteorite groups is poorly known. For example, published values for CO chondrites differ by more than a factor of five. With `vary_hydrogen = TRUE`, every body gets its own hydrogen in each material, drawn at random from the uncertainty. The spread between bodies then shows how much the uncertain hydrogen matters. The default is `FALSE`.

## Uncertainties

All values are in wt. % hydrogen. The data file `AccretR_materials.csv` has the same numbers.

| Material | Default value | Uncertainty | Distribution | Source of the uncertainty |
|---|---|---|---|---|
| CI | 1.853 | 0.947 to 1.853 | Uniform | Low: mean of Alais and Orgueil in Vacher et al. (2020), Table 1. High: the default, from Lodders et al. (2025), Table 4 |
| CM | 1.152 | 0.870 to 1.152 | Uniform | Low: mean of seven meteorites in Vacher et al. (2020), Table 1. High: the default, from Lodders (2021), Table 1 |
| CR | 0.421 | ± 0.087 | Normal | Alexander et al. (2012), Table S1, standard error |
| CO | 0.100 | 0.100 to 0.546 | Uniform | Low: Lodders (2021). High: ALH 77307 in Alexander et al. (2012), Table S1 |
| CV | 0.281 | 0.030 to 0.281 | Uniform | Low: mean of two Allende samples in Braukmüller et al. (2018), Table 1. High: Lodders (2021) |
| CK | 0.013 | 0.013 to 0.114 | Uniform | Low: Karoonda in Vacher et al. (2020), Table 1. High: NWA 4964_01 in Altunayar-Unsalan and Unsalan (2022), Table 1 |
| Ryugu | 1.036 | ± 0.0043 | Normal | Yokoyama et al. (2025), Table 1 |
| Bennu | 0.918 | ± 0.0303 | Normal | Wang et al. (2027), Table 7 |

The ± values are 1 sigma. In a uniform distribution, any value in the range is equally likely. Comets, water ice and the compositions of the 2021 model have no uncertainty in the data file, so their hydrogen stays fixed.

The uncertainty of CR is a standard error, calculated from [Alexander et al. (2012)](https://doi.org/10.1126/science.1223474), Table S1, as the standard deviation divided by the square root of the number of meteorites: 0.2885/√11 = 0.087. The average is 0.548 wt. %. The 11 meteorites include GRO 95577 (1.288 wt. %) and Al Rais (0.893 wt. %), which contain much more hydrogen than the others. Without these two, the average is 0.428 wt. %, close to the default value.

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
| Fixed fractions of the 2021 model | Fixed | 2.75 | 2.75 ± 0.06 | 2.63 to 2.88 |
| Fixed fractions of the 2021 model | Varies | 2.80 | 2.80 ± 0.33 | 2.17 to 3.43 |
| Distance rule with a width of 0.2 | Varies | 2.79 | 2.81 ± 0.53 | 1.84 to 3.92 |
| Any mix of six chondrites | Varies | 4.78 | 5.02 ± 1.81 | 2.12 to 9.10 |

The uncertain hydrogen hardly changes the median of the 2021 mix, but it makes the 95% range about five times as wide. If any mix is allowed, it lowers the mean from 5.71 to 5.02 wt. %, mostly because CI chondrites are on average drier than their default value.

## Hand calculations

These values were calculated independently of the code. The tests compare its results with them.

One draw: changing CM from 1.152 to 1.000 wt. % hydrogen gives x = -1.4916 g, 41.786 wt. % oxygen (from 42.487) and 2.359 wt. % carbon (from 2.324).

Pure materials: the maximal water is 8.9365 × h. A uniform distribution from a to b has the mean (a + b)/2 and the standard deviation (b - a)/√12.

| | CI | CM | CV | CO | CK | CR |
|---|---|---|---|---|---|---|
| Mean water (wt. %) | 12.511 | 9.035 | 1.390 | 2.886 | 0.567 | 3.762 |
| Standard deviation (wt. %) | 2.337 | 0.727 | 0.648 | 1.151 | 0.261 | 0.777 |
| Mass fraction f in the 2021 mix (%) | 0.04 | 12.83 | 26.93 | 19.52 | 26.29 | 14.39 |
| f × standard deviation (wt. %) | 0.001 | 0.093 | 0.174 | 0.225 | 0.069 | 0.112 |

The mean of the 2021 mix, with 0.01% comet, is 2.796 wt. %. The standard deviation is the square root of the sum of the squares in the last row, 0.327 wt. %. CO causes 47% of the variance (the square of the standard deviation), CV 28%, CR 12%, CM 8% and CK 4%.

## CI and CM chondrites

Meteorites take up water from the air, and laboratories remove it in different ways. Alexander et al. (2012) kept their powders in desiccators at room temperature, to avoid losing water of the meteorite. [Vacher et al. (2020)](https://doi.org/10.1016/j.gca.2020.05.007) heated theirs to 120 °C in a vacuum for 48 hours. The same meteorites contain less hydrogen after heating. All values are in wt. % hydrogen.

| Meteorite | Group | Alexander et al. (2012), Table S1 | Vacher et al. (2020), Table 1 | Difference |
|---|---|---|---|---|
| Mighei | CM | 1.130 | 0.910 | -19% |
| Murchison | CM | 1.070 | 0.828 | -23% |
| Murray | CM | 1.158 | 0.842 | -27% |
| LON 94102 (Alexander) and LON 94101 (Vacher), which are paired | CM | 0.928 | 0.832 | -10% |
| Orgueil | CI | 1.563 | 0.930 | -40% |

**Neither method is proven right.** Alexander et al. (2012) state that drying at room temperature probably does not remove all water from Earth. Vacher et al. (2020) argue that heating removed mostly water from Earth, because the ratio of deuterium to hydrogen in the lost water is like that on Earth, except in LON 94101. They add that CI chondrites may also have lost a small amount of their own water. The ranges therefore include both.

- **CM, low value:** 0.870 is the mean of Aguas Zarcas, LON 94101, Maribo, Mighei, Mukundpura, Murchison and Murray. Two other CM chondrites in the table are left out: Jbilet Winselwan (0.471), which may have lost water when it was heated in its parent body, and Paris, whose two values differ (0.686 in an altered area, and 0.530 from an earlier study). With the average of Paris, the mean would be 0.837.
- **CM, high value:** The default value of 1.152 agrees with Alexander et al. (2012), whose average is 1.156 for 37 meteorites. Meteorites that were paired, which means that they probably fell as one, count as one value. Heated samples, Bells and Essebi are left out.
- **CI, low value:** 0.947 is the mean of Alais (0.963) and Orgueil (0.930). It is close to the 0.94 ± 0.05 that [Yokoyama et al. (2023)](https://doi.org/10.1126/science.abn7850) measured in samples of the asteroid Ryugu.
- **CI, high value:** The default value, from Lodders et al. (2025), is higher than the 1.55 ± 0.02 of Alexander et al. (2012) in Orgueil and Ivuna. Its published uncertainty of 0.171 is in the data file but is not used, because the difference between the laboratories is much larger.

The two CM averages are for different sets of meteorites, so part of their difference comes from the selection. For the four meteorites in both papers, the average of Vacher et al. (2020) is 0.80 times that of Alexander et al. (2012). Applied to the 37 meteorites, this ratio gives 0.92 instead of 0.870.

The range of CV chondrites already includes both kinds of measurement. The five CV chondrites in Vacher et al. (2020) contain 0.060 to 0.191 wt. %. Kaba has 0.225 wt. % in Alexander et al. (2012) and 0.110 wt. % in Vacher et al. (2020).

## CK chondrites

Few CK chondrites have a published hydrogen content, and only two of them, Karoonda and Kobe, were seen to fall. The others lay in Antarctica or a desert, where they can take up water. All values are in wt. % hydrogen. Water was converted with 8.9365 g of water per g of hydrogen.

| Meteorite | Type and find | Hydrogen | Source and method |
|---|---|---|---|
| Karoonda | CK4, fall | 0.013 ± 0.004 (2 sigma) | Vacher et al. (2020), Table 1. Dried at 120 °C for 48 hours, then mass spectrometry |
| Kobe, powder | CK4, fall | 0.014 ± 0.006 (1 sigma) | [Oura et al. (2002)](https://doi.org/10.2343/geochemj.36.295), Table 3. Prompt gamma rays |
| Kobe, four lumps | CK4, fall | 0.003 to 0.012 | Same source, calculated from H/Si and 15.1 wt. % Si |
| EET 87526, EET 87860 | CK5, Antarctica | 0.056, 0.034 | [Jarosewich (1990)](https://doi.org/10.1111/j.1945-5100.1990.tb00717.x), Table 2, from 0.50 and 0.30 wt. % bound water |
| LEW 87009 | CK5, Antarctica | Below 0.011 | Same source, from less than 0.1 wt. % bound water |
| ALH 85002 | CK4, Antarctica | No water detected | Braukmüller et al. (2018), Table 1 |
| NWA 4964, two samples | CK3, desert | 0.114, 0.111 | [Altunayar-Unsalan and Unsalan (2022)](https://doi.org/10.1007/s10765-022-03064-3), Table 1, from the mass lost between 200 and 800 °C |

The default value and the low limit are from Karoonda, because it was seen to fall and was dried before the analysis, and Kobe agrees with it. The high limit is the wetter sample of NWA 4964. These choices have limits:

- **The high value may include water from Earth.** NWA 4964 is moderately rusted, and more than half of its mass loss between 200 and 800 °C occurred below 400 °C, where iron oxyhydroxides such as rust release their water. The method also counts all of that loss as water.
- **The material that formed CK chondrites may have been wetter.** They were heated in their parent body, and heating drives out hydrogen. Vacher et al. (2020) suggest a significant loss of this kind for CV chondrites. Values measured today may therefore be too low for the material that built a moon.
- **Lodders (2021) lists 0.48 wt. %**, about 37 times as much as Karoonda, without naming the samples. It is not used, because none of the measurements above is close to it. With 0.48, the 2021 mix would have 3.85 wt. % maximal water instead of 2.75.
- **The water-based values may lack the hydrogen in organic matter.** This applies to the values from Jarosewich (1990), Braukmüller et al. (2018) and Altunayar-Unsalan and Unsalan (2022).
- **Oura et al. (2002) call their hydrogen contents information values**, because their method needs further work to quantify hydrogen.

## Limits

- **The uniform distribution is an assumption.** The two published values for each group do not show how likely the values between them are.
- **The average hydrogen of CI, CM, CV, CO and CK differs from the default value**, because the default is at one end of each range. This changes the mean water of the 2021 mix by +0.39 wt. % for CO, +0.12 for CK, -0.30 for CV and -0.16 for CM. The changes nearly cancel, so the mean rises only from 2.75 to 2.80 wt. %. That is a coincidence of the ranges, and in other mixes the mean changes more.
- **The low CV value is water and not total hydrogen.** [Braukmüller et al. (2018)](https://doi.org/10.1016/j.gca.2018.07.023) measured the water released from 5 mg samples heated to 1100 °C. Hydrogen in organic matter may be missing, so the total hydrogen may be higher. Two samples of the CV chondrite Allende gave 0.08 and 0.45 wt. % water, and their mean of 0.265 wt. % contains 0.030 wt. % hydrogen.
- **The CK range comes from heated and weathered meteorites.** The section on CK chondrites above explains its limits.
- **The high CO value comes from one meteorite.** Alexander et al. (2012) selected ALH 77307 because it is the most primitive CO chondrite, and more heated ones contain much less hydrogen. It was found in Antarctica, where weathering may have changed its hydrogen.
- **A higher value for the same meteorite is not used.** Braukmüller et al. (2018) measured 6.36 wt. % water in ALH 77307, which contains 0.71 wt. % hydrogen. The total hydrogen of a sample should be at least as high as the hydrogen in its water, so this does not agree with the 0.546 wt. % total hydrogen of Alexander et al. (2012). The reason is unknown. The range uses 0.546 because it is a measurement of hydrogen itself. Water taken up on Earth can only raise a measured value, so a high value from an Antarctic meteorite is less certain than a low one.
- **CO and CR have no measurement after heating to 120 °C**, so their values may include water from Earth.
- **The CI range matters only in mixes with much CI.** CI is 0.04% of the mass of the 2021 mix.
- **The uncertainties do not include the full difference between meteorites.** The CM range is the disagreement between laboratories, and the CR uncertainty is that of the group average. The standard deviation between meteorites in Alexander et al. (2012) is 0.146 wt. % for CM and 0.288 wt. % for CR. It would be the better choice for a body made of material like a single meteorite.
- **CR hydrogen was measured without coarse metal.** Alexander et al. (2012) removed it from the CR samples with a magnet, so the hydrogen of whole CR chondrites is probably lower than in Table S1. Only the uncertainty comes from that table. The default value is from Lodders (2021).
- **Only hydrogen varies.** Lodders (2021), the source for five of the six chondrite groups, gives no uncertainty for each of the other elements. Each material varies independently.
- **All added or removed hydrogen is in water.** Some hydrogen of chondrites is in organic matter, which would change carbon instead of oxygen. The maximal water depends on hydrogen alone in these mixes, so the assumption affects only the other elements.
- **Density and heat capacity do not change** with the hydrogen of a material.
