# Mixes that differ between bodies

Nobody knows how much of each meteorite group went into Europa. With fixed fractions in `material_prob`, all bodies of a run come from the same mix, so their spread says nothing about this. A function in `material_prob` gives every body its own mix. Two such functions are described here, which answer different questions about Europa:

- `AccretR_jupiter_distance_rule()`: how much could the water vary if the rule of Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143, is right, but the distances in it are uncertain?
- `AccretR_any_mix()`: how much could the water vary if nothing is known about the fractions?

A third function, `AccretR_supply_delivery()`, is described in `supply-delivery-mixes.md`.

## Equations

Distance rule: Pⱼ ∝ 1/(dⱼ exp(zⱼ))², with zⱼ drawn from a normal distribution with mean 0 and standard deviation `width`

Pⱼ is the probability that a particle is made of material j, and dⱼ is the distance of the material from Jupiter in AU. Each zⱼ is drawn independently.

Any mix: wⱼ = eⱼ/Σ eₖ, with eⱼ drawn from an exponential distribution with mean 1

wⱼ is the mass fraction of material j. These fractions have a Dirichlet distribution with all parameters equal to 1, so every set of fractions that adds up to 1 is equally likely.

The fractions are drawn once for each body, from the random number stream of that body and before its first particle. A run with `seed` therefore gives the same result for any number of `cores`.

## Results for Europa

Maximal water in wt. %, for the current compositions and 2,000 bodies of 50 to 150 km particles, with seed 2021. The 95% range runs from the 2.5th to the 97.5th percentile.

| Mix | Median | Mean ± standard deviation | 95% range |
|---|---|---|---|
| Distance rule with a width of 0.2, six chondrites and the ice-rich comet | 2.69 | 2.74 ± 0.50 | 1.89 to 3.87 |
| Any mix of six chondrites | 5.45 | 5.71 ± 2.31 | 2.03 to 10.74 |

The distances are 12 AU for CI and the comet, 0.76 for CM, 0.60 for CV and CK, 0.72 for CO and 0.84 for CR. They give the fractions of the 2021 recipe. The chondrite distances are based on Desch et al. (2018), and that of the comet is a choice of the 2021 model.

The two ranges must not be added together. The second already includes every mix of the six chondrites, and so also those that the distance rule gives.

## Hand calculations

These values were calculated independently of the code. The tests compare its results with them. The water of each pure chondrite is in `maximal-water.md`. Hydrogen sets the limit in all of them, so the water of a mix is the mean of its materials, weighted by mass.

Any mix: the mean is the mean of the n materials, and the variance is their variance (with divisor n) divided by n + 1. For CI 16.559, CM 10.295, CV 2.511, CO 0.894, CK 0.116 and CR 3.762 wt. %, this gives 5.690 ± 2.221 wt. %.

Distance rule: the mass fractions for a width of 0 are

fⱼ = (ρⱼ/dⱼ²)/Σ (ρₖ/dₖ²)

where ρ is the particle density in kg/m³. For small widths, the standard deviation of the water W is approximately

2 × width × √(Σ (fⱼ (Wⱼ - W))²)

| | CI | CM | CV | Comet | CO | CK | CR |
|---|---|---|---|---|---|---|---|
| f (%) | 0.04 | 12.83 | 26.93 | 0.01 | 19.52 | 26.29 | 14.39 |
| f × (Wⱼ - W) (wt. %) | 0.005 | 0.967 | -0.065 | 0.004 | -0.363 | -0.693 | 0.145 |

This gives W = 2.753 wt. % and a standard deviation of 0.502 wt. % for a width of 0.2. CM causes most of the spread. The exact equation, evaluated for one million sets of distances, gives 2.774 ± 0.507 wt. %.

## Limits

- The width is an assumption. Desch et al. (2018), https://doi.org/10.3847/1538-4365/aad95f, the source of the chondrite distances, give one modeled distance for each group, without an error (Tables 3 and 4). Without the chance variation from the number of particles, a width of 0.1 gives a standard deviation of 0.25 wt. %, 0.2 gives 0.51 wt. % and 0.4 gives 1.01 wt. %. A result should always be reported with its width.
- The distances assume that Jupiter formed 3.0 AU from the Sun, while Desch et al. (2018) allow 2.9 to 3.2 AU. A different place for Jupiter would change all distances together, but the distance rule varies each one independently. This is also an assumption.
- CI chondrites formed 15 AU from the Sun or farther, so their 12 AU from Jupiter is a lower limit. The 12 AU of the comet is the choice of the 2021 model and does not come from Desch et al. (2018).
- The distance rule is only for the moons of Jupiter. `supply-delivery-mixes.md` explains why it cannot be moved to another planet.
- The distance rule tests the distances and not the rule itself. Whether the fractions follow 1/d² is a separate question.
- The range of any mix depends on the list of materials. Leaving out CI, the wettest chondrite, or adding a comet or ice would change it. "Equally likely" describes a lack of knowledge and is not a measured probability.
- The spread also contains the chance variation from the number of particles. With 50 to 150 km particles this is about 0.1 wt. % or less, which hardly changes the standard deviations above. Runaway growth adds about 0.5 wt. % for the mix of the distance rule, so it hides the effect of the distances.
- The uncertainty of the material compositions is not included in these results. `hydrogen-uncertainty.md` shows the effect of the uncertain hydrogen.
