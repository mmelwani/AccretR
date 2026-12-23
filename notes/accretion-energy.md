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

## Comparison with a uniform sphere

A uniform sphere releases 3GM/5R per kilogram. The Europa growth track is R ∝ M^0.306, so its density increases with mass and the sum tends to GM/(1.694 R), which is 1.6% below the uniform sphere.

| Europa | E/M (MJ/kg) | Compared with 3GM/5R |
|---|---|---|
| 100 km particles, CM | 1.2118 | -1.60% |
| 30 km particles, CM | 1.2114 | -1.61% |
| 2021 recipe, 300 bodies, seed 2021 | 1.269 | +0.8% |

Runaway growth in the 2021 recipe gives about 2% more than the small-particle limit, because its impacts are large (up to about 12% of the body's mass near the final size) and each one uses the mass and radius after the impact. The mean accretion energy of the recipe is (6.28 ± 0.28) × 10²⁸ J.
