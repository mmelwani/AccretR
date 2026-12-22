# Accretion energy

v2.0.0 added G M/R once per particle, which is an energy per kilogram, and labeled the sum in joules. The result therefore depended on the number of particles. Each impact is now weighted by its mass, and the sum is in joules.

## Equation

E = Σ G Mᵢ mᵢ / Rᵢ

| Symbol | Meaning | Unit |
|---|---|---|
| E | Gravitational energy released by accretion | J |
| G | Gravitational constant, 6.67408e-11 | m³ kg⁻¹ s⁻² |
| mᵢ | Mass of impact i | kg |
| Mᵢ, Rᵢ | Mass and radius of the body after impact i | kg, m |

The sum is the discrete form of the heating term G M (dM/dt)/R in Equation 1 of Bierson and Nimmo (2020), https://doi.org/10.3847/2041-8213/aba11a.

## Limits

- Impacts are at escape velocity. Barr and Canup (2008), https://doi.org/10.1016/j.icarus.2008.07.004, add an approach speed of half the escape velocity, which raises the energy by 25%.
- The binding energy of each particle is neglected, which requires particles much smaller than the body. The papers give no numerical size limit, so the code has no warning for it.
- E is the energy released. It does not include radiation, so it is not the heat retained by the body.

## Expected results, set before the code was changed

A uniform sphere releases 3GM/5R per kilogram. The Europa growth track is R ∝ M^0.306, so its density increases with mass and the sum tends to GM/(1.694 R), which is 1.6% below the uniform sphere.

The energies below come from a separate script that applies the equation to pure CM chondrite, or to one material of 2,800 kg/m³ for runaway growth.

| Europa | Expected E/M (MJ/kg) | Compared with 3GM/5R |
|---|---|---|
| 100 km particles | 1.2118 | -1.6% |
| 30 km particles | 1.2114 | -1.6% |
| Runaway growth from a 10 m seed, 300 bodies | 1.27 ± 0.02 | +0.7% |

The test requires E/M within 2% of 3GM/5R at 100 km and 30 km, and a change of less than 1% between the two sizes.

Runaway growth gives about 2% more than the small-particle limit, because its impacts are large (up to about 12% of the body's mass near the final size) and each one uses the mass and radius after the impact.

## Measured results

These results are from R 4.3.3.

| Europa | E/M (MJ/kg) | Compared with 3GM/5R |
|---|---|---|
| 100 km particles, CM | 1.2118 | -1.60% |
| 30 km particles, CM | 1.2114 | -1.61% |
| 2021 recipe, 300 bodies, seed 2021 | 1.269 | not computed |

The mean accretion energy of the 2021 recipe is (6.28 ± 0.28) × 10²⁸ J. All other v2.0.0 reference results are unchanged.
