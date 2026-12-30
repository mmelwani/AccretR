# Mixes from supply and delivery

`AccretR_jupiter_distance_rule()` sets the fraction of a material from its distance to Jupiter. The rule has no upper limit close to the planet, so it cannot be moved to another planet by changing the distances. `AccretR_supply_delivery()` replaces the distance with two inputs for each reservoir of material:

- supply: the mass of the reservoir
- delivery: the fraction of that mass that reached the disk in which the moon formed

`AccretR_jupiter_distance_rule()` stays, so that the 2021 results can be reproduced.

## Equations

Wₖ ∝ Sₖ × Dₖ

wⱼ = Wₖ × uⱼ, for each material j in reservoir k

- Wₖ is the mass fraction of reservoir k in the moon. The Wₖ add up to 1.
- Sₖ and Dₖ are the supply and the delivery of reservoir k. Only the ratios between reservoirs matter, so they have no units and one reservoir can be set to 1.
- uⱼ is the share of material j within its reservoir, drawn as in `AccretR_any_mix()`. Every division within a reservoir is equally likely.

S and D are each given as a lower and an upper limit. For every body, one value is drawn between them, uniformly in its logarithm:

S = S_low × (S_high/S_low)^x, with x drawn uniformly between 0 and 1

The fractions are mass fractions, so the function needs `material_prob_type = "mass"`.

## Inputs for Europa

All values are relative to the inner reservoir.

| Reservoir | Materials | Supply | Delivery |
|---|---|---|---|
| Inner | CM, CV, CO, CK and CR chondrites | 1 | 1 |
| Outer | CI chondrites and the ice-rich comet | 2 to 5 | 1/49 to 1/3 |

**Supply.** This is calculated and not measured. It is the ratio of the masses between 10 AU and just beyond Neptune (17.2 or 21.3 AU) and between 7 and 10 AU. A surface density that falls as 1/r gives 2.4 to 3.8, and one that falls as 1/√r gives 3.0 to 5.1. The orbits of Neptune are those of Anderson et al. (2025), plus 1 AU. Shibata and Izidoro (2026) use 1/r for planetesimals. The limits of the regions are assumptions.

**Delivery.** No published simulation gives the delivery from both reservoirs to the disk around Jupiter. The values are a substitute from the asteroid belt. In the 24 simulations of Anderson et al. (2025), bodies that start inside 10 AU reach the belt 3 to 49 times more efficiently than those that start outside it, with a median of 7.4. Nesvorný et al. (2024) find a factor of 10 to 30 between 5 to 10 AU and 15 to 25 AU.

The efficiencies are from Table 1 of the preprint of Anderson et al. (2025). Recalculated from the particle data published with the paper, the factor is 5 to 60 with a median of 9. This counts bodies that end between 2.16 and 4 AU with an eccentricity below 0.4, and assumes that they started evenly between 7.3 and 21 AU.

## Results for Europa

Maximal water in wt. %, for 2,000 bodies of 50 to 150 km particles, with seed 2021. The 95% range runs from the 2.5th to the 97.5th percentile.

| Outer reservoir | Median | Mean ± standard deviation | 95% range |
|---|---|---|---|
| CI and the ice-rich comet | 8.44 | 9.17 ± 3.85 | 3.56 to 17.99 |
| CI only | 6.56 | 6.67 ± 2.19 | 3.00 to 10.95 |

Whether comets belong in the outer reservoir is a choice, so both results should be reported. The outer reservoir makes up 24% of the mix on average, with a 95% range of 5 to 54%. The distance rule of 2021 gives 0.05% for CI and the comet. Most of the spread comes from the delivery.

## Hand calculations

These values were calculated independently of the code. The tests compare its results with them. The water of each pure material is CI 16.559, CM 10.295, CV 2.511, CO 0.894, CK 0.116, CR 3.762 and the ice-rich comet 37.27 wt. %. Hydrogen sets the limit in all of them, so the water of a mix is the mean of its materials, weighted by mass. The mean is 3.516 wt. % for the inner reservoir and 26.91 wt. % for the outer one with the comet.

With a supply of √10, the middle of its range, the outer fraction is S × D/(1 + S × D):

| Delivery | Outer fraction | Water (wt. %) |
|---|---|---|
| 1/3 | 0.513 | 15.52 |
| 1/7.36 | 0.301 | 10.55 |
| 1/49 | 0.061 | 4.93 |

The moments of the distributions, calculated without random numbers, give 9.078 ± 3.865 wt. % with the comet and 6.616 ± 2.167 wt. % without it.

## Limits

- Delivery to the asteroid belt stands in for delivery to the disk around Jupiter. The two need not agree. In Shibata and Izidoro (2026), the bodies that reach the belt start closer to the Sun than those captured around Jupiter.
- The delivery of CI chondrites could be close to zero. Anderson et al. (2025) argue that CI bodies reached the belt only after the gas was gone. If the same applies to Europa, only the inner reservoir remains, with 3.52 ± 1.48 wt. % water.
- The supply depends on the inner edge of the inner reservoir. The supply above uses 7 AU, the start of the simulations that give the delivery. The distances in `material-mixes.md` place the CM, CV, CO, CK and CR chondrites 3.6 to 3.8 AU from the Sun. With an inner edge of 3.6 AU, the supply is 1.1 to 2.7, partly below the range used here. The mean water of Europa is then 7.1 wt. % with the comet and 5.5 wt. % without it, compared with 9.1 and 6.6 wt. %.
- The uncertainty of the hydrogen is not included in the results above. The default hydrogen of CI and CM chondrites is the upper end of its range, so including it lowers the water. With `vary_hydrogen = TRUE`, the same runs give 8.66 ± 3.72 wt. % with the comet and 5.67 ± 1.77 wt. % without it. The hydrogen of the comet stays fixed.
- Uniform draws of the logarithm describe a lack of knowledge. The ranges are not measured probabilities, and a result should always be reported with its inputs.
- The division within a reservoir ignores that some chondrite groups may have been more common than others.
- The inputs apply to Jupiter. Another planet needs its own delivery, and possibly its own reservoirs.
- Europa receives no separate ice, and a loss of water during or after accretion is not modeled.

## Sources

- Anderson et al. (2025), https://doi.org/10.1038/s41550-025-02635-2, with the preprint, https://arxiv.org/abs/2507.22649
- Nesvorný et al. (2024), https://doi.org/10.1016/j.epsl.2023.118521. The preprint was used, https://arxiv.org/abs/2311.16053.
- Shibata and Izidoro (2026), preprint, https://arxiv.org/abs/2611.14733
