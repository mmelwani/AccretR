# Nickel, chromium, manganese and phosphorus

Some materials have no published value for Ni, Cr, Mn or P. AccretR accepts such materials, and the result shows how much of the body has no value. The other 13 elements need a value in every material.

## Rule for tracking an element

An element is tracked if it reaches 0.1 wt. % in at least one group of carbonaceous chondrites. N, K and Cl stay below or near that limit in most groups, but are tracked because they matter for volatiles, radioactive heating and salts.

| Element | Highest value (wt. % of the meteorite) | Group |
|---|---|---|
| Ni | 1.41 | CO |
| Cr | 0.364 | CR |
| Mn | 0.194 | CI |
| P | 0.115 | CO |

## Equations

For a body made of particles k with mass m_k, where w_ik is the wt. % of element i in particle k:

- W_i = 100 × Σ_k m_k w_ik / Σ_i Σ_k m_k w_ik, where a missing w_ik adds nothing
- S_i = 100 × (mass of the particles without a value for element i) / (mass of the body)

W_i is the reported wt. % of element i. S_i is the reported mass share without a value, in %.

## Sources

CI and its 1-sigma uncertainties are from [Lodders et al. (2025)](https://doi.org/10.1007/s11214-025-01146-w), Table 4. CM, CV, CO, CK and CR are from [Lodders (2021)](https://doi.org/10.1007/s11214-021-00825-8), Table 1. `chondrite-compositions.md` describes the scaling, and `comet-67p-composition.md` the comet.

| wt. % | CI | CI, 1 sigma | CM | CV | CO | CK | CR | Water ice | Comet 67P, ice-rich | Comet 67P, dust-rich |
|---|---|---|---|---|---|---|---|---|---|---|
| Ni | 1.114 | 0.030 | 1.252 | 1.403 | 1.413 | 1.325 | 1.362 | 0 | no value | no value |
| Cr | 0.261 | 0.012 | 0.310 | 0.361 | 0.356 | 0.363 | 0.365 | 0 | 0.048 | 0.056 |
| Mn | 0.193 | 0.015 | 0.170 | 0.147 | 0.164 | 0.145 | 0.173 | 0 | 0.082 | 0.096 |
| P | 0.099 | 0.009 | 0.098 | 0.110 | 0.115 | 0.110 | 0.084 | 0 | 0.004 | 0.002 |

## Missing values

- A material has 15 numbers (13 elements, density and heat capacity) or 19, with Ni, Cr, Mn and P last. A material with 15 numbers has no value for the four. In a material with 19 numbers, `NA` marks a missing value.
- If some materials in the mix have a value for an element and others do not, the result for that element is a lower limit. One warning per call names the element, the materials without a value and their mean share of the body's mass.
- If no material in the mix has a value, the element is `NA` and does not enter the normalization. This is the case for the recipe `"Europa2021"`, whose materials have 13 elements. There is no warning, because the result itself shows `NA`.
- The result list and the text summary give the mean mass share without a value for each of the four elements.

## Limits

- When an element is a lower limit, the other elements are slightly too high, because the body is scaled to 100 wt. %. The error is at most the missing mass, which is about 2 wt. % for a chondrite that lacks all four.
- Comet 67P has no value for Ni. Its P is a lower limit, because it comes from the ice only.
- The 2021 chondrites have no rows for the four elements in `AccretR_materials.csv`.

## Hand calculations

- Maximal water of each material, from H × 8.93648, in wt. %: CI 16.559, CM 10.295, CV 2.511, CO 0.894, CK 2.547 and CR 3.762.
- The seven-material 2021 mix with the current chondrites has Ni 1.359, Cr 0.355, Mn 0.157 and P 0.106 wt. %. `AccretR()` gives the same values.
- In a mix of CM with 17 elements and CI with 13, where a mean share S of the mass (in %) has no value, Ni is 1.252 × (1 - S/100). Cr, Mn and P follow in the same way.
