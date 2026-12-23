# Compositions of Ryugu and Bennu

The asteroids Ryugu and Bennu are added as the materials `Ryugu` and `Bennu`. Their compositions come from analyses of the samples returned by the spacecraft Hayabusa2 and OSIRIS-REx. No other material changes.

## Equation

w_i = 100 × c_i / Σ c_j

This is the scaling in `chondrite-compositions.md`. c_i is the published concentration of element i in wt. %, and the sum runs over the 17 elements that AccretR tracks. It is 99.340 for Ryugu and 99.078 for Bennu. The result is rounded to 0.001 wt. %. A standard deviation is multiplied by the same factor, which is treated as exact.

## Sources

| Values | Source |
|---|---|
| Ryugu, 17 elements | [Yokoyama et al. (2025)](https://doi.org/10.2343/geochemj.GJ25002), Table 1, column for all samples. Averages of published data, weighted by sample mass |
| Ryugu density, 1790 ± 310 kg/m³ | [Miyazaki et al. (2023)](https://doi.org/10.1186/s40623-023-01904-6), mean and 1-sigma variation of 637 grains |
| Bennu, 14 elements | [Wang et al. (2027)](https://doi.org/10.1016/j.gca.2026.11.022), Table 7. H, C and N are averages of three samples measured by [Foustoukos et al. (2026)](https://doi.org/10.1016/j.gca.2026.05.028), Table 1 |
| Bennu O, Si and Cl | [Yurimoto et al. (2026)](https://doi.org/10.1111/maps.70158), Table 1, sample OREX-803156-0 |
| Bennu density, 1640 ± 110 kg/m³ | [Ryan et al. (2026)](https://doi.org/10.1038/s41467-026-68505-1), Supplementary Table 2, averaged here |
| Heat capacities, 500 J/(kg K) | Assumed, as for CI and CK chondrites |

The Bennu density is the mean of 28 particles, 1637 ± 113 kg/m³ (1 sigma), rounded. The mean leaves out the three small particles marked with an asterisk in the table. It uses the volume from structured light scanning where the table also gives one from X-ray tomography.

## Values

All values are in wt. %. The published uncertainties are 2 sigma for Ryugu and 1 sigma for Bennu. `AccretR_materials.csv` gives 1 sigma for both, as it does for CI, so the Ryugu uncertainties are halved. The scaled uncertainties have four decimals, because that of Ryugu K is 0.0004.

| Element | Ryugu, published | Ryugu, scaled | Bennu, published | Bennu, scaled |
|---|---|---|---|---|
| H | 1.0291 ± 0.0085 | 1.036 ± 0.0043 | 0.9100 ± 0.0300 | 0.918 ± 0.0303 |
| C | 4.4928 ± 0.1702 | 4.523 ± 0.0857 | 4.0900 ± 0.0361 | 4.128 ± 0.0364 |
| N | 0.1454 ± 0.0017 | 0.146 ± 0.0009 | 0.2277 ± 0.0142 | 0.230 ± 0.0143 |
| O | 39.5000 ± 0.2844 | 39.762 ± 0.1431 | 39.1000 ± 0.3000 | 39.464 ± 0.3028 |
| Na | 0.6099 ± 0.0054 | 0.614 ± 0.0027 | 0.5968 ± 0.0323 | 0.602 ± 0.0326 |
| Mg | 11.0722 ± 0.0633 | 11.146 ± 0.0319 | 10.4279 ± 0.4198 | 10.525 ± 0.4237 |
| Al | 0.9131 ± 0.0064 | 0.919 ± 0.0032 | 0.9069 ± 0.0626 | 0.915 ± 0.0632 |
| Si | 12.5520 ± 0.0738 | 12.635 ± 0.0371 | 13.4100 ± 0.0700 | 13.535 ± 0.0707 |
| P | 0.1302 ± 0.0019 | 0.131 ± 0.0010 | 0.1103 ± 0.0091 | 0.111 ± 0.0092 |
| S | 5.7013 ± 0.0259 | 5.739 ± 0.0130 | 6.6725 ± 0.1223 | 6.735 ± 0.1234 |
| Cl | 0.0776 ± 0.0021 | 0.078 ± 0.0011 | 0.0840 ± 0.0020 | 0.085 ± 0.0020 |
| K | 0.0522 ± 0.0008 | 0.053 ± 0.0004 | 0.0618 ± 0.0069 | 0.062 ± 0.0070 |
| Ca | 1.3908 ± 0.0151 | 1.400 ± 0.0076 | 0.9599 ± 0.0782 | 0.969 ± 0.0789 |
| Cr | 0.2681 ± 0.0020 | 0.270 ± 0.0010 | 0.2880 ± 0.0310 | 0.291 ± 0.0313 |
| Mn | 0.2489 ± 0.0017 | 0.251 ± 0.0009 | 0.2040 ± 0.0108 | 0.206 ± 0.0109 |
| Fe | 19.9692 ± 0.1091 | 20.102 ± 0.0549 | 19.8433 ± 1.1466 | 20.028 ± 1.1573 |
| Ni | 1.1873 ± 0.0068 | 1.195 ± 0.0034 | 1.1853 ± 0.0737 | 1.196 ± 0.0744 |

## Limits

- **Bennu combines two data sets.** Wang et al. (2027) give no O, Si or Cl, so these come from one analysis of 22.2 mg by Yurimoto et al. (2026). That sample contains 13.13 wt. % Mg, which is 26% more than the 10.43 wt. % of Wang et al. (2027), so it may not represent the average.
- **Bennu silicon may be too high.** The combined data give Si/Mg = 1.29 by mass, against 1.12 in CI chondrites (Lodders et al. 2025) and 1.13 in Ryugu. Scaling the CI ratio to the Mg of Wang et al. (2027) would give 11.6 wt. % Si. The measured value stays, because the scaled one would assume that Bennu has the CI ratio. With 11.6 wt. % Si, the maximal water of pure Bennu would be 8.36 wt. %.
- **Bennu sulfur needs confirmation.** The 6.67 wt. % is the average of two analyses from one laboratory. Wang et al. (2027) state that it may reflect analytical issues and ask for further studies. Yurimoto et al. (2026) measured 6.26 wt. %.
- **Bennu hydrogen depends on the preparation.** Foustoukos et al. (2026) heated the samples at 120 °C for 48 hours before the analysis. Yurimoto et al. (2026) recommend 0.99 wt. % H, which includes 1.25 wt. % interlayer water. With 0.99 wt. % H, the maximal water of pure Bennu would be 8.92 wt. %.
- **Ryugu oxygen and chlorine each rest on one analysis** of 24.1 mg.
- **Ryugu P, Ca and Mn vary between particles.** Yokoyama et al. (2025) attribute this to unevenly distributed minor minerals such as dolomite and apatite. The paper estimates that at least 750 mg from sample chamber A and 400 mg from chamber C are needed to average the variation to within 5%. The uncertainties in the table come from the measurements and do not include this variation.
- **The densities are those of grains and particles** of up to about 1 cm for Ryugu and 6 g for Bennu. The asteroids are less dense, because they are rubble piles with large voids. The spread of 310 kg/m³ for Ryugu comes mainly from the estimate of the grain volumes. [Nakamura et al. (2023)](https://doi.org/10.1126/science.abn8671) measured 1790 ± 80 kg/m³ for 16 grains with X-ray tomography.
- **The heat capacity of 500 J/(kg K) is too low above about 150 K.** It is kept so that Ryugu and Bennu can be compared with the chondrites, which use the same constant. Nakamura et al. (2023), Table 1, measured 865 ± 16 J/(kg K) for Ryugu at 298 K. For Bennu, Fig. 1 of Opeil et al. (2025, 56th Lunar and Planetary Science Conference, abstract 2089) shows about 500 J/(kg K) at 150 K and 630 at 200 K, and Fig. 1 of Biele et al. (2025, same conference, abstract 2062) shows about 820 at 300 K. The value affects the surface temperature and has no effect on the composition.
- AccretR does not use the uncertainties yet.

## Expected results, set before the values were entered

- The elements of each material add up to 100.000 wt. %.
- Maximal water, from H × 8.93648 (see `maximal-water.md`), is 9.258 wt. % for pure Ryugu and 8.204 for pure Bennu. Hydrogen sets the limit in both, because the oxygen would allow 44.8 and 44.4 wt. %. Pure CI gives 16.559 wt. %.
- The recipe `"Europa2021"` still gives 3.55 ± 0.62 wt. %, and all seven v2.0.0 reference runs match, because no existing row changes.
- A mix of Ryugu, Bennu and chondrites gives no warning, because both have values for Ni, Cr, Mn and P.

## Measured results

With R 4.3.3, all 12 test files pass, with 252 checks. The elements of Ryugu and Bennu each add up to 100.000 wt. %. The maximal water of pure Ryugu and pure Bennu matches the expected 9.258 and 8.204 wt. %. The recipe `"Europa2021"` gives 3.55 ± 0.62 wt. %, and all seven v2.0.0 reference runs match.
