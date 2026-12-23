# Nickel, chromium, manganese and phosphorus

AccretR now tracks Ni, Cr, Mn and P as well as the 13 earlier elements. A material without values for them still works, and the result shows how much of the body has no value.

## Rule for tracking an element

An element is tracked if it reaches 0.1 wt. % in at least one group of carbonaceous chondrites. N, K and Cl stay below or near that limit in most groups, but are tracked because they matter for volatiles, radioactive heating and salts.

| Element | Highest value (wt. % of the meteorite) | Group |
|---|---|---|
| Ni | 1.41 | CO |
| Cr | 0.364 | CR |
| Mn | 0.194 | CI |
| P | 0.115 | CO |

## Equations

w_i = 100 × c_i / Σ c_j

This is the scaling in `chondrite-compositions.md`, with the sum over 17 elements instead of 13. CK hydrogen stays at 0.285 wt. %, and the other 16 elements of CK add up to 99.715.

For a body made of particles k with mass m_k:

- W_i = 100 × Σ_k m_k w_ik / Σ_i Σ_k m_k w_ik, where a missing w_ik adds nothing
- S_i = 100 × (mass of the particles without a value for element i) / (mass of the body)

W_i is the reported wt. % of element i. S_i is the reported mass share without a value, in %.

## Sources

CI and its 1-sigma uncertainties are from [Lodders et al. (2025)](https://doi.org/10.1007/s11214-025-01146-w), Table 4. CM, CV, CO, CK and CR are from [Lodders (2021)](https://doi.org/10.1007/s11214-021-00825-8), Table 1. The exceptions for chlorine and CK hydrogen are in `chondrite-compositions.md`.

| wt. % | CI | CI, 1 sigma | CM | CV | CO | CK | CR | Water ice | Comet 67P |
|---|---|---|---|---|---|---|---|---|---|
| Ni | 1.114 | 0.030 | 1.252 | 1.403 | 1.413 | 1.325 | 1.362 | 0 | no value |
| Cr | 0.261 | 0.012 | 0.310 | 0.361 | 0.356 | 0.363 | 0.365 | 0 | no value |
| Mn | 0.193 | 0.015 | 0.170 | 0.147 | 0.164 | 0.145 | 0.173 | 0 | no value |
| P | 0.099 | 0.009 | 0.098 | 0.110 | 0.115 | 0.110 | 0.084 | 0 | no value |

The other 13 elements decrease by 1.6 to 2.0% of their value, because the same total of 100 wt. % now includes four more elements.

## Missing values

- A material has 15 numbers (13 elements, density and heat capacity) or 19, with Ni, Cr, Mn and P last. A material with 15 numbers has no value for the four. In a material with 19 numbers, `NA` marks a missing value.
- If some materials in the mix have a value for an element and others do not, the result for that element is a lower limit. One warning per call names the element, the materials without a value and their mean share of the body's mass.
- If no material in the mix has a value, the element is `NA` and does not enter the normalization. This is the case for the recipe `"Europa2021"`, which keeps its 13 elements. There is no warning, because the result itself shows `NA`.
- The result list and the text summary give the mean mass share without a value for each of the four elements.

## Limits

- When an element is a lower limit, the other elements are slightly too high, because the body is scaled to 100 wt. %. The error is at most the missing mass, which is about 2 wt. % for a chondrite that lacks all four.
- Comet 67P had no value for the four elements when this note was written. `comet-67p-composition.md` adds Cr, Mn and P, so only Ni is still missing. The results below use the earlier comet.
- The 2021 chondrites have no rows for the four elements in `AccretR_materials.csv`.

## Expected results, set before the code was written

- The recipe `"Europa2021"` still gives 3.55 ± 0.62 wt. % maximal water, with `NA` for the four elements. All seven v2.0.0 reference runs match.
- The seven-material 2021 mix with the new compositions gives 3.399 wt. % maximal water by hand, and Ni 1.359, Cr 0.355, Mn 0.157 and P 0.106 wt. %. The comet supplies 0.012% of the mass on average.
- With one seed, the maximal water of that mix changes by 3.399 - 3.548 = -0.149 from the recipe. The change per body has a standard deviation of about 0.16 (see `chondrite-compositions.md`; the CM hydrogen changes by 19% instead of 18%), so the limit for 300 bodies is 4 × 0.16 / √300 = 0.037.
- Maximal water of each material, from H × 8.93648, in wt. %: CI 16.559, CM 10.295, CV 2.511, CO 0.894, CK 2.547 and CR 3.762.
- A mix of CM with 17 elements and CI with 13, half of the mass each: with a mean share S of the mass without a value, Ni is 1.252 × (1 - S/100), and Cr, Mn and P follow in the same way. S is 50% on average.
- A material with values for Ni and Cr only gives those two without a warning when it is the whole body, and `NA` for Mn and P.

## Measured results

These results are from R 4.3.3, for Europa with seed 2021 and 300 bodies (first two rows), or seed 1 and 30 bodies (last row). All values except the share are in wt. %.

| Mix | Maximal water | Ni | Cr | Mn | P | Mass share without a value (%) |
|---|---|---|---|---|---|---|
| Recipe `"Europa2021"` | 3.55 ± 0.62 | NA | NA | NA | NA | 100 |
| Same seven materials with the new compositions | 3.41 ± 0.49 | 1.359 | 0.355 | 0.157 | 0.106 | 0.015 |
| CI, CM and comet 67P, as in the README example | 10.36 ± 0.02 | 1.251 | 0.310 | 0.170 | 0.098 | 0.056 |

The maximal water of the seven-material mix changes by -0.140, within the limit of -0.149 ± 0.037. All seven v2.0.0 reference runs match.
