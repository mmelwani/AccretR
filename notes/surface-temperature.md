# Surface temperature

AccretR estimates how hot impacts could make the surface of a body when it reaches its final mass and radius. The estimate is an upper limit for impacts at orbital speed, because it leaves out the heat that the surface radiates to space. Version 2.0.0 added the full temperature rise again for every particle, so its surface temperatures of up to millions of kelvin are wrong.

## Equation

T = T_nebula + (2π/3) G ρ R²/Cp - Σ Xᵢ Lᵢ/Cᵢ

This is Equation 25 of Lunine and Stevenson (1982), https://doi.org/10.1016/0019-1035(82)90166-X.

| Symbol | Meaning | Value or source |
|---|---|---|
| T_nebula | Disk temperature, K | Argument of `AccretR()` |
| ρ, R | Mean density (kg/m³) and radius (m) of the body | Growth track |
| Cp | Specific heat of the accreted material, J/kg/K | Mass-weighted mean of the values in `AccretR_materials.csv` |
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

## Hand calculations

These values were calculated independently of the code. The tests compare most of them with its results.

These are for a Europa of 4.799e22 kg and 1560.8 km, for which GM/(2R) = 1.026e6 J/kg.

| Cp (J/kg/K) | X | T_nebula (K) | T (K) | Case |
|---|---|---|---|---|
| 500 | 0 | 30 | 2082.1 | No water |
| 500 | 0.1276 | 30 | 2003.0 | CM chondrite of the 2021 recipe, cooled 10 K by melting and 69 K by vaporization |
| 2510 | 0.1276 | 30 | 375.5 | Limited by vaporization |
| 3000 | 0.8 | 30 | 308.2 | Melting only |
| 4300 | 0.5 | 40 | 273.15 | Limited by melting |
| 4300 | 0.1276 | 30 | 268.6 | Too cold to melt |

`AccretR()` gives 2003.3 K for a Europa of that CM chondrite with 100 km particles and 2003.1 K with 30 km particles. The 2021 recipe gives 2105 ± 37 K with 300 bodies and seed 2021.
