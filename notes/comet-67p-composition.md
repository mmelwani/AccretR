# Composition of comet 67P

AccretR uses comet 67P/Churyumov-Gerasimenko, the target of the Rosetta mission, to represent cometary material. The composition combines the element ratios of the ice and of the dust in [Rubin et al. (2019)](https://doi.org/10.1093/mnras/stz2086). The amount of dust for each part of ice is uncertain, so there are two versions: `Comet_67P_ice_rich` has 3 parts dust to 1 part ice by mass, and `Comet_67P_dust_rich` has 7 parts dust to 1 part ice. The recipe `"Europa2021"` uses the composition of the 2021 model, `Comet_67P_2021`. The name `Comet_67P` of version 2.0.0 no longer exists, so a script that uses it stops with an error.

## Equations

- Element i in the dust or in the ice, in wt. %: w_i = 100 × x_i A_i / Σ_j x_j A_j
- Element i in the comet, in wt. %: W_i = (R × w_i,dust + w_i,ice) / (1 + R)

x_i is the number of atoms of element i for each oxygen atom, A_i is the atomic weight in g/mol, and R is the dust-to-ice ratio by mass. W_i is rounded to 0.001 wt. %.

## Sources

The ratios are the bulk ice and dust columns of Table 3 in Rubin et al. (2019). The dust column is based on [Bardyn et al. (2017)](https://doi.org/10.1093/mnras/stx2640), except for sulfur.

| Atoms per O atom | Ice | Dust |
|---|---|---|
| H | 1.75 | 0.99, from an assumed H/C of 1 |
| C | 0.0829 | 1.00 |
| N | 0.00851 | 0.0347 |
| O | 1 | 1 |
| S | 0.0155 | 0.0263, from an assumed S/Fe of 0.5 |
| Cl | 0.000119 | no value |
| P | 0.000092 | no value |
| Na | not listed | 0.0147 |
| Mg | not listed | 0.0211 |
| Al | not listed | 0.00321 |
| Si | not listed | 0.184 |
| K | not listed | 0.000389 |
| Ca | not listed | 0.00100 |
| Cr | not listed | 0.000489 |
| Mn | not listed | 0.000789 |
| Fe | not listed | 0.0526 |

- Bardyn et al. (2017) detected hydrogen and sulfur in the dust but did not quantify them. The paper assumes H/C = 1, and S/Fe = 0.5 as in chondrites. Table 3 of Rubin et al. (2019) leaves dust sulfur blank, so the S/Fe of Bardyn et al. (2017) fills the gap. The CI values in Table 4 of [Lodders et al. (2025)](https://doi.org/10.1007/s11214-025-01146-w), 5.18 wt. % S and 18.5 wt. % Fe, give an S/Fe of 0.49 by atoms.
- The assumed H/C of 1 agrees with [Isnard et al. (2019)](https://doi.org/10.1051/0004-6361/201834797), who measured H/C = 1.04 ± 0.16 by atoms, the average of 33 dust particles.
- The ice column rests on Table 2 of Rubin et al. (2019). Its hydrocarbons match Table 2 of [Schuhmann et al. (2019)](https://doi.org/10.1051/0004-6361/201834666) for May 2015. Its main sulfur species match Table 3 of [Calmonte et al. (2016)](https://doi.org/10.1093/mnras/stw2601), corrected for photodissociation and ionization. Calmonte et al. (2016) give S/O = 0.0147 from H₂O, CO₂, CO and O₂ only. Rubin et al. (2019) count all oxygen-bearing molecules in their value of 0.0155.
- The dust nitrogen comes from [Fray et al. (2017)](https://doi.org/10.1093/mnras/stx2002), who measured N/C = 0.035 ± 0.011 by atoms, the average of 27 dust particles. The dust column above gives 0.0347 / 1.00 = 0.035.
- The density is 537.8 ± 0.6 kg/m³, from Table 1 of [Pätzold et al. (2019)](https://doi.org/10.1093/mnras/sty3171), rounded to 538. It is the bulk density before perihelion. The value after perihelion is 537.3 ± 0.6 kg/m³. Both materials use 538, because it is the density of the whole porous nucleus.
- The heat capacity of 1000 J/(kg K) is an assumed value. [Hu et al. (2019)](https://doi.org/10.1051/0004-6361/201834631) state in Section 2.3 that little is known about the heat capacity of the comet, and adopt 1000 J/(kg K) for the bulk material (Table 2). Version 2.0.0 cited "Hu et al. (2017)", which fits two papers: [MNRAS 469, S295](https://doi.org/10.1093/mnras/stx1607) and [A&A 604, A114](https://doi.org/10.1051/0004-6361/201629910). The first lists 1000 J/(kg K) in Table 1 without a source, and calls a constant heat capacity a simplification. The second adopts it in Section 4.2.1 with a conductivity of 0.002 W/(m K) and a density of 500 kg/m³. Together, the three values give a thermal inertia of about 30 W K⁻¹ m⁻² s^(1/2), the median of the range of 10 to 50 derived from Rosetta microwave measurements. The heat capacity alone is not measured. The current comet cites the 2019 paper, because it discusses the heat capacity itself.
- Rubin et al. (2019) use dust-to-ice ratios of 1 and 3 as examples. Pätzold et al. (2019) find that a ratio of 3 to 7 is reasonable for the nucleus, and that a ratio of 1 or less is unrealistic, because the nucleus would then be a porous icy body with little dust. The review by [Choukroun et al. (2020)](https://doi.org/10.1007/s11214-020-00662-1) finds it difficult to set firm limits, and describes opposing views.

## Values

| wt. % | `Comet_67P_ice_rich`, ratio 3 | `Comet_67P_dust_rich`, ratio 7 | `Comet_67P_2021` |
|---|---|---|---|
| H | 4.170 | 3.348 | 11.283 |
| C | 24.088 | 27.246 | 26.814 |
| Mg | 0.974 | 1.136 | 0.985 |
| Al | 0.164 | 0.192 | 0.178 |
| Si | 9.811 | 11.446 | 10.434 |
| S | 2.242 | 2.188 | 1.789 |
| Ca | 0.076 | 0.089 | 0.082 |
| Fe | 5.577 | 6.506 | 6.035 |
| O | 51.012 | 45.756 | 40.652 |
| Na | 0.642 | 0.749 | 0.696 |
| K | 0.029 | 0.034 | 0.031 |
| Cl | 0.005 | 0.003 | 0.001 |
| N | 1.077 | 1.153 | 1.021 |
| Ni | no value | no value | no value |
| Cr | 0.048 | 0.056 | no value |
| Mn | 0.082 | 0.096 | no value |
| P | 0.004 | 0.002 | no value |

The columns for `Comet_67P_ice_rich` and `Comet_67P_2021` add up to 100.001 because of rounding. The column for `Comet_67P_dust_rich` adds up to 100.000.

## Limits

- **P and Cl are lower limits.** They come from the ice only, because the papers give no value for the dust. The code cannot detect this, so it gives no warning.
- **Ni has no value.** Neither paper gives one. A mix with the comet therefore reports Ni as a lower limit, with a warning.
- **Dust hydrogen is uncertain.** Dust supplies 45% of the hydrogen at a ratio of 3, and 66% at a ratio of 7. At a ratio of 3, with the H/C of 1.04 ± 0.16 from Isnard et al. (2019), and C/O fixed at 1.00, the maximal water of the pure comet is 38.1 wt. %, with a range of 35.4 to 40.7. The comet keeps the published H/O of 0.99, which gives 37.3 and lies inside this range. The published range of H/O in the dust is wider, 0.42 to 2.13, because C/O is also uncertain. That range alone changes the maximal water of the pure comet from 37.3 to between 27.6 and 55.7 wt. %.
- **The dust-to-ice ratio is uncertain.** The two materials are the ends of the range of 3 to 7 in Pätzold et al. (2019). `Comet_67P_ice_rich` is the icier end, and is still mostly dust. The maximal water of the pure comet falls from 37.3 to 29.9 wt. % across this range.
- The other dust ratios are uncertain by a factor of about 2 or more. These uncertainties are not in `AccretR_materials.csv`, and AccretR does not use them.
- The heat capacity is a constant 1000 J/(kg K), which ignores its change with temperature and dust-to-ice ratio. Hu et al. (2019) give 500 to 1500 J/(kg K) as the range of commonly adopted values. The value affects the surface temperature and has no effect on the composition.

## Hand calculations

- The weight percentages of the dust are O 40.5, C 30.4, Si 13.1, Fe 7.4, H 2.5 and Mg 1.3. Fig. 10 of Bardyn et al. (2017) gives 41, 30, 13, 7.5, 2.5 and 1.3.
- Maximal water of the pure comet is 37.265 wt. % at a ratio of 3 and 29.920 wt. % at a ratio of 7. Hydrogen sets the limit in both, because the oxygen would allow 57.4 and 51.5 wt. %. Oxygen sets the limit of 45.774 wt. % for `Comet_67P_2021`.
- The seven-material 2021 mix with the current compositions gives 3.391 wt. % maximal water, 0.157 less than with the compositions of the recipe.

`AccretR()` gives 3.40 ± 0.48 wt. % for that mix with 300 bodies and seed 2021.
