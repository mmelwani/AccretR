# Surface temperature

The surface temperature is now calculated once, from the final mass and radius of the body. v2.0.0 added the full temperature rise again for every particle, so it reported millions of kelvin and the value depended on particle size. The second temperature output, "temperature difference at body surface over accretion disk temperature", had the same error and is withdrawn.

## Equation

T = T_nebula + (2π/3) G ρ R²/Cp - Σ Xᵢ Lᵢ/Cᵢ

This is Equation 25 of Lunine and Stevenson (1982), https://doi.org/10.1016/0019-1035(82)90166-X.

| Symbol | Meaning | Value or source |
|---|---|---|
| T_nebula | Disk temperature, K | Argument of `AccretR()` |
| ρ, R | Mean density (kg/m³) and radius (m) of the body | Growth track |
| Cp | Specific heat of the accreted material, J/kg/K | Mass-weighted mean of the values in `AccretR.R` |
| Xᵢ | Mass fraction of species i in the accreted material | Water only, with the maximal water content from `notes/maximal-water.md` |
| Lᵢ | Latent heat, J/kg | 3.34e5 for melting and 2.26e6 for vaporization |
| Cᵢ | Specific heat of species i, J/kg/K | 4184 for water |

The second term equals GM/(2R Cp). GM/(2R) is the kinetic energy per kilogram of a particle in Keplerian orbit at the surface.

## Choices that are not in the paper

- Melting applies above 273.15 K and vaporization above 375.5 K. The second value is where Equation 23 of the paper gives a vapor pressure of 1 bar. The pressure is an assumption, because AccretR has no atmosphere.
- Neither phase change cools the surface below its own temperature, because the paper describes them as a buffer.
- X is the water content of the whole body, so the type of the last particle does not matter.

## Limits

- The result is an upper limit only for the impact energy in the equation, because radiation is left out. The accretion energy output assumes impacts at escape velocity, which is twice as much energy per kilogram, so the two outputs do not describe the same impacts.
- The values for super-Earths are not physical. With the default ice and CI mix, runaway growth, 100 bodies and seed 2021, OceanWorld gives 85,000 ± 6,000 K and TelluricWorld 201,000 ± 9,000 K. The paper applies the equation to Jupiter's moons, and it includes no melting or vaporization of rock and no radiation.
- The paper takes the lower of this temperature and that of an adiabatic gas envelope. AccretR has no envelope.
- The paper also considers dehydration of serpentine and brucite for Europa, which is not included.
- The paper states no range of validity, so the code has no warning for one.

## Expected results, set before the code was changed

These are hand calculations for a Europa of 4.799e22 kg and 1560.8 km, for which GM/(2R) = 1.026e6 J/kg.

| Cp (J/kg/K) | X | T_nebula (K) | T (K) | Case |
|---|---|---|---|---|
| 500 | 0 | 30 | 2082.1 | No water |
| 500 | 0.1276 | 30 | 2003.0 | CM chondrite, cooled 10 K by melting and 69 K by vaporization |
| 2510 | 0.1276 | 30 | 375.5 | Limited by vaporization |
| 3000 | 0.8 | 30 | 308.2 | Melting only |
| 4300 | 0.5 | 40 | 273.15 | Limited by melting |
| 4300 | 0.1276 | 30 | 268.6 | Too cold to melt |

A CM Europa built by `AccretR()` must be within 0.5% of 2003 K with both 100 km and 30 km particles, and the two must agree within 0.1%.

## Measured results

These results are from R 4.3.3, with T_nebula = 30 K.

| Europa | T (K) |
|---|---|
| CM chondrite, 100 km particles | 2003.3 |
| CM chondrite, 30 km particles | 2003.1 |
| 2021 recipe, 300 bodies, seed 2021 | 2105 ± 37 |
