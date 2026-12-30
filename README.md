# AccretR: A planetary accretion and composition code in R

What are icy moons and ocean worlds made of, and how much water could they contain? That depends on the material that built them. Meteorites, comets, and primitive returned asteroid samples are used as stand-ins for that material, because their compositions have been measured, and are plausible representatives of the building blocks.

AccretR builds a moon or planet from mixes of these materials, and calculates the composition and the largest possible water content of the result. It builds many bodies for each mix, because the particles that happen to form a body change its composition. It also calculates the energy released by impacts, and an upper limit for the surface temperature.

- **Bodies:** Jupiter's moon Europa, Saturn's moons Titan and Enceladus, the dwarf planet Ceres, and generic ocean-world and telluric-world super-Earths.
- **Materials:** carbonaceous chondrites (primitive meteorites, in the groups CI, CM, CR, CK, CO and CV), samples of the asteroids Ryugu and Bennu, comet 67P/Churyumov-Gerasimenko and pure water ice. Other materials can be added.
- **Elements:** H, C, N, O, Na, Mg, Al, Si, P, S, Cl, K, Ca, Cr, Mn, Fe and Ni.

This page describes the development version. The latest release, v2.0.0 "Banana", has fewer arguments and materials, and gives wrong accretion energies and surface temperatures.

## How the model works

1. A body starts as a small seed, and particles are added to it. The user chooses the size of the particles.
2. Each particle is made of one material, such as CM chondrite or ice, picked at random. The user sets the probability of each material.
3. After each particle, the radius of the body is calculated from its mass with a growth track, which is an equation that relates mass to radius for each type of body. The density of the body therefore follows from the growth track and does not depend on the materials.
4. The body is complete when it reaches its final radius, which is the measured radius for the moons and Ceres, for example 1,560.8 km for Europa, and twice the radius of the Earth for the super-Earths. Its composition is the sum of its particles.
5. Many bodies are built in this way. Their mean is the expected composition, and their standard deviation shows how much it varies by chance. This variation is larger for large particles, because fewer of them make up a body. It includes the uncertainty of the materials only if the user asks for it, as described in [Uncertain hydrogen](#uncertain-hydrogen).

The maximal water content is the water that would form if all the hydrogen of the body combined with its oxygen. A real body has less, because some hydrogen and oxygen stay in rock and organic matter.

## Installation

AccretR is an R package. Install it from GitHub in R or RStudio:

```r
install.packages("remotes")
remotes::install_github("mmelwani/AccretR")
```

Earlier versions were a script. `source("AccretR.R")` no longer works, because `library(AccretR)` replaces it. Calls to `AccretR()` and the names of the materials stay the same. Older scripts can keep using the files of [v2.0.0](https://github.com/mmelwani/AccretR/releases/tag/2.0.0).

Objects left in the workspace by the script hide those of the package, and `AccretR()` then still runs the old code. RStudio can restore such a workspace by itself. After using the script, save what is needed and start with an empty workspace, or clear it with `rm(list = ls())`, which deletes every object in it.

## Usage

Load the package and call `AccretR()` with the arguments for the scenario. `?AccretR` opens the help page.

```r
library(AccretR)

# Europa as in Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143. The seed makes the run repeatable.
result <- AccretR(recipe = "Europa2021", bootstrap_n = 300, seed = 2021)
result[["Mean maximum H2O wt. %"]]               # 3.548417
result[["Standard deviation maximum H2O wt. %"]] # 0.6204861
```

This run builds 300 separate bodies from seven materials. They contain at most 3.55 ± 0.62 wt. % water on average, and the value published in 2021 is 3.5 ± 0.6 wt. %. The ± value is the standard deviation between bodies. The recipe uses the chondrite and comet compositions of the 2021 model. With the current default compositions, the same mix gives 2.77 ± 0.55 wt. %.

Other mixes and bodies need no recipe:

```r
# Europa built from CI and CM chondrites and comet 67P,
# with each probability equal to 1/(distance from Jupiter in AU)^2, as in Melwani Daswani et al. (2021),
# https://doi.org/10.1029/2021GL094143. The CI and CM formation distances are from Desch et al. (2018),
# https://doi.org/10.3847/1538-4365/aad95f. The comet is assumed to form 15 to 30 AU from the Sun.
result <- AccretR(body = "Europa",
                   material_list = list(list("CI", CI_composition), list("CM", CM_composition), list("Comet", Comet_67P_ice_rich)),
                   material_prob = c(6.94e-3, 1.73, runif(1, 1.37e-3, 6.94e-3)),
                   bootstrap_n = 100)

# Super-Earth of water ice and CI chondrite, in equal numbers of particles. This is the default.
result <- AccretR()
```

The mix of CI, CM and comet gives about 10.3 wt. % maximal water. It contains more hydrogen than the 2021 mix, because it leaves out CV, CO, CK and CR chondrites.

`AccretR()` returns a named list of summary statistics (median, mean and standard deviation of elemental wt. %, maximal H2O wt. %, particle count, body radius, mass and density, accretion energy, and an upper limit on surface temperature without radiation). It also saves two ggplot2 figures, one with composition histograms and one with body property histograms, in the working directory. By default it also writes a text summary of the result to `AccretR_output_<body>.txt`. The result, the figures and their histograms are also kept in the workspace, for example as `AccretR_result`.

The surface temperature is not realistic, above all for the super-Earths, because the equation includes no radiation and no melting or vaporization of rock. The default OceanWorld mix with runaway growth gives about 85,000 K. The limit applies to impacts at orbital speed, with an energy of GM/(2R) per kilogram, whereas the accretion energy assumes impacts at escape velocity, or GM/R.

### Arguments

| Argument | Description | Default |
|---|---|---|
| `body` | Preset name: one of `"Europa"`, `"Titan"`, `"Enceladus"`, `"Ceres"`, `"OceanWorld"`, `"TelluricWorld"`. Each preset sets both the growth track and the termination radius. | `"OceanWorld"` |
| `material_list` | List of `list(name, composition_vector)` building blocks to accrete from (e.g. `CI_composition`, `CM_composition`, `Comet_67P_ice_rich`, `Comet_67P_dust_rich`, `Ryugu`, `Bennu`, `Water_ice`). `?materials` lists the full set. | 50/50 water ice + CI chondrite |
| `material_prob` | Fraction of each entry of `material_list`, by number of particles or by mass (see `material_prob_type`). Must be the same length as `material_list`. Normalized automatically. A function gives every body its own mix, as described in [Uncertain mixes](#uncertain-mixes). | `c(0.5, 0.5)` |
| `seed_radius_m` | Starting ("seed") body radius, in meters. | `500` |
| `T_nebula` | Nebula/circumplanetary disk temperature, in Kelvin, used for the surface temperature, from Lunine and Stevenson (1982). | `30` |
| `particle_radius_fn` | `function(total_body_radius, n)` returning the radii of the next `n` particles in meters, as described in [Particle size](#particle-size). A function without the argument `n` must return one radius, and is slower for small particles. | 50 to 150 km |
| `bootstrap_n` | Number of separate bodies to build. | `100` |
| `cores` | Number of parallel workers to use. | all detected cores minus 1 |
| `out_file` | Path to write a text summary of the result list. `NULL` names the file from `body`, and `NA` writes no file. | `NULL` |
| `seed` | Whole number that makes a run repeatable, for any number of `cores`. `NULL` gives a different result every run. | `NULL` |
| `material_prob_type` | `"number"`: `material_prob` is the fraction of particles made of each material, so dense materials supply more of the mass. For example, equal numbers of ice and CI particles give 37% ice by mass. `"mass"`: `material_prob` is the fraction of the accreted mass, averaged over many particles. | `"number"` |
| `recipe` | Name of a published recipe. `"Europa2021"` sets the body, materials, fractions, a 10 m seed body and runaway growth. Arguments given in the call take priority over the recipe. | `NULL` |
| `vary_hydrogen` | `TRUE` draws the hydrogen of the materials for every body from its uncertainty, as described in [Uncertain hydrogen](#uncertain-hydrogen). | `FALSE` |

Passing an unknown `body`, `recipe` or `material_prob_type`, or a `material_prob` whose length doesn't match `material_list`, stops the run with an error that names the problem.

### Particle size

The particle size affects how much the composition varies between bodies. With large particles, few of them make up a body, so chance matters more. For the 2021 mix, the maximal water varies by ± 0.6 wt. % with runaway growth and by ± 0.07 wt. % with 100 km particles. The mean is nearly the same.

| Type | Particle radius | `particle_radius_fn` | Time |
|---|---|---|---|
| A, runaway growth | 0.1 to 0.5 times the radius of the body | `function(r, n) runif(n, 0.1*r, 0.5*r)` | Seconds for 300 Europas |
| B, impactors on Jupiter's large moons | 1 to 1,000 m | `function(r, n) runif(n, 1, 1000)` | About 45 minutes for each Europa |
| C, pebbles | 0.005 to 0.5 m | `function(r, n) runif(n, 0.005, 0.5)` | Not feasible, because a Europa needs about 10²⁰ particles |
| D, embryos (default) | 50 to 150 km | `function(r, n) runif(n, 0.5, 1.5)*100000` | Seconds for 100 Europas |

### Uncertain mixes

The fractions of the materials that built a moon are poorly known. A function in `material_prob` draws new fractions for every body, so that the results show the effect. The package has three:

- `AccretR_jupiter_distance_rule()` keeps the rule of the 2021 model, in which the fraction of a material is 1/(distance from Jupiter)², and varies the distances. It is only for the moons of Jupiter. The user chooses how much, because the source of the chondrite distances gives one modeled distance for each group, without an error.
- `AccretR_any_mix()` makes every mix of the materials equally likely.
- `AccretR_supply_delivery()` groups the materials into reservoirs. The mass fraction of a reservoir is proportional to its mass (supply) and to the share of it that reached the disk in which the moon formed (delivery). It can also be used for the moons of other planets, with supply and delivery values for that planet.

```r
chondrites <- list(list("CI", CI_composition), list("CM", CM_composition), list("CV", CV_composition),
                   list("CO", CO_composition), list("CK", CK_composition), list("CR", CR_composition))

# Each distance (in AU) varies by a factor of about 1.2, because exp(0.2) = 1.22
result <- AccretR(body = "Europa", material_list = chondrites,
                  material_prob = AccretR_jupiter_distance_rule(c(12, 0.76, 0.6, 0.72, 0.6, 0.84), width = 0.2),
                  bootstrap_n = 2000, seed = 2021)

# Any mix
result <- AccretR(body = "Europa", material_list = chondrites,
                  material_prob = AccretR_any_mix(6), material_prob_type = "mass",
                  bootstrap_n = 2000, seed = 2021)
result[["2.5th percentile maximum H2O wt. %"]]  # 2.030435
result[["97.5th percentile maximum H2O wt. %"]] # 10.73933

# Supply and delivery, relative to the chondrites that formed inside 10 AU from the Sun. CI formed outside.
result <- AccretR(body = "Europa", material_list = chondrites,
                  material_prob = AccretR_supply_delivery(c("outer", rep("inner", 5)),
                                                          supply = list(inner = 1, outer = c(2, 5)),
                                                          delivery = list(inner = 1, outer = c(1/49, 1/3))),
                  material_prob_type = "mass", bootstrap_n = 2000, seed = 2021)
result[["2.5th percentile maximum H2O wt. %"]]  # 2.999251
result[["97.5th percentile maximum H2O wt. %"]] # 10.95315
```

With the distance rule, 95% of the bodies have 1.9 to 3.8 wt. % maximal water. With any mix, 95% have 2.0 to 10.7 wt. %, and with supply and delivery 3.0 to 11.0 wt. %. Adding the ice-rich comet to the outer reservoir raises the last range to 3.6 to 18.0 wt. %. These ranges answer different questions and should be reported separately. `notes/material-mixes.md` and `notes/supply-delivery-mixes.md` give the methods and their limits. The values of supply and delivery for Jupiter are estimates, because no published simulation gives the delivery to its moons from both regions.

### Uncertain hydrogen

Hydrogen sets the maximal water, but the hydrogen of some meteorite groups is poorly known. With `vary_hydrogen = TRUE`, every body gets its own hydrogen in each material, drawn at random from the uncertainty. Water is added to the material or removed from it to reach that value.

```r
# Europa from the chondrites of the previous example, with the fractions of the 2021 model
result <- AccretR(body = "Europa", material_list = chondrites,
                  material_prob = 1/c(12, 0.76, 0.6, 0.72, 0.6, 0.84)^2,
                  vary_hydrogen = TRUE, bootstrap_n = 2000, seed = 2021)
result[["2.5th percentile maximum H2O wt. %"]]  # 2.163294
result[["97.5th percentile maximum H2O wt. %"]] # 3.412844
```

In this example, 95% of the bodies have 2.2 to 3.4 wt. % maximal water, compared with 2.6 to 2.9 wt. % if the hydrogen is fixed. CO and CV chondrites cause most of the difference. For all groups except CR, any value between a low and a high published one is taken as equally likely, which is an assumption. The other elements do not have an uncertainty of their own, because the source of five of the six chondrite groups gives none. `notes/hydrogen-uncertainty.md` gives the sources, the method and the limits, and `?hydrogen_uncertainty` explains how to give the uncertainty of another material.

`notes/europa-water-spread.md` compares the spread from the particle size, the distances, the mix and the hydrogen.

### Material data

The data frame `AccretR_materials` has one row for each material and quantity, with columns for the value, unit, uncertainty and source. The quantities are 17 elements, density and heat capacity. It is read from [`inst/extdata/AccretR_materials.csv`](inst/extdata/AccretR_materials.csv).

- The chondrite compositions are from [Lodders et al. (2025)](https://doi.org/10.1007/s11214-025-01146-w) for CI and [Lodders (2021)](https://doi.org/10.1007/s11214-021-00825-8) for the others, scaled to 100 wt. % over the 17 elements. `notes/chondrite-compositions.md` lists the exceptions and the limits. For example, the hydrogen of CK chondrites is 0.013 wt. %, measured in the meteorite Karoonda, while Lodders (2021) lists 0.48 wt. %.
- `Comet_67P_ice_rich` has 3 parts dust to 1 part ice by mass, and `Comet_67P_dust_rich` has 7 parts dust to 1 part ice. `Comet_67P_ice_rich` is the icier end of the range of 3 to 7 in [Pätzold et al. (2019)](https://doi.org/10.1093/mnras/sty3171), and is still mostly dust. Both use the element ratios of [Rubin et al. (2019)](https://doi.org/10.1093/mnras/stz2086). Their P and Cl are lower limits because the dust has no values, and the code does not warn about this. The name `Comet_67P` of v2.0.0 no longer exists. `AccretR_material(AccretR_materials, "Comet_67P_2021")` returns its composition. `notes/comet-67p-composition.md` gives the sources and limits.
- `Ryugu` and `Bennu` are the compositions of the returned asteroid samples, scaled to 100 wt. % over the 17 elements. Ryugu is from [Yokoyama et al. (2025)](https://doi.org/10.2343/geochemj.GJ25002), and Bennu from [Wang et al. (2027)](https://doi.org/10.1016/j.gca.2026.11.022), with O, Si and Cl from [Yurimoto et al. (2026)](https://doi.org/10.1111/maps.70158). Those three rest on one 22.2 mg analysis, and the silicon may be too high. `notes/ryugu-bennu-compositions.md` gives the sources and limits, including those of the densities.
- The rows whose material ends in `_2021` are the chondrite and comet compositions of v2.0.0, which the recipe `"Europa2021"` uses. `AccretR_material(AccretR_materials, "CM_2021")` returns one of them.
- The chondrite heat capacities are a constant 500 J/(kg K), rounded from measurements between 77 and 300 K for CM, CV, CO and CR, and assumed for CI and CK. Heat capacity rises with temperature, so the constant value overestimates the surface temperature of bodies that become warmer than about 300 K, and underestimates that of colder bodies. `notes/chondrite-compositions.md` gives the sources. Ryugu and Bennu use the same 500 J/(kg K), although about 820 to 870 was measured near 300 K.
- The other sources are those stated in v2.0.0 and have not yet been checked against the papers. "not confirmed" means that v2.0.0 stated no source.
- Ni, Cr, Mn and P may be missing, as Ni is for comet 67P and all four are for the `_2021` rows. Other values may not.
- The elements of CI, Ryugu and Bennu, the hydrogen of CR, and the densities of the comet, Ryugu and Bennu have uncertainties in the file, given as 1 sigma. The hydrogen of CI, CM, CV, CO and CK has a range, in the columns `minimum` and `maximum`. AccretR uses only those of hydrogen, and only with `vary_hydrogen = TRUE`. The large uncertainties of the comet elements are in `notes/comet-67p-composition.md`. Any other blank uncertainty is unknown.

### Materials without Ni, Cr, Mn or P

A material passed to `material_list` has either 15 numbers (H, C, Mg, Al, Si, S, Ca, Fe, O, Na, K, Cl, N, density and heat capacity) or 19, with Ni, Cr, Mn and P last. `NA` marks a missing value of these four, and a material with 15 numbers has none of them.

- If only some materials in the mix have a value for an element, its result is a lower limit, and the other elements are slightly too high. A warning names the materials and their share of the mass, and the result includes that share, for example `Mean mass share without Ni value (%)`.
- If no material has a value, the result is `NA`. This is the case for the recipe `"Europa2021"`.

### Repeatable runs

With `seed`, a run gives the same result every time, for any number of `cores`:

```r
result <- AccretR(body = "Europa", seed = 2021)
```

`seed` also applies to functions given as `particle_radius_fn` and `material_prob`. It does not apply to random numbers in the arguments themselves, such as `runif()` inside `material_prob` in the first examples, because R draws those in the calling session. Call `set.seed()` before `AccretR()` to make them repeatable as well.

### Running on an HPC

The code has been run successfully on the Texas Advanced Computing Center (TACC) Stampede2 HPC (https://www.tacc.utexas.edu/systems/stampede2).

## How to cite

Work that uses AccretR should cite Melwani Daswani et al. (2021), https://doi.org/10.1029/2021GL094143, and name the release or commit of the code. Results also depend on the material compositions, whose sources are in `AccretR_materials`.

## Tests

The tests need the packages `testthat`, `png`, `foreach` and `doParallel`. They run as part of the standard check of an R package, from the folder that contains the repository:

```sh
R CMD build AccretR
R CMD check --no-manual AccretR_*.tar.gz
```

Results must match the v2.0.0 output saved in `tests/testthat/reference/`, except the accretion energies and surface temperatures, which were corrected after v2.0.0. The check also runs on GitHub for every pull request.

## Planned changes

1) Make the timing of accretion adjustable, so that the rate of radiative loss of accretional heat can change.
2) Calculate how much of the maximal water reservoir melts and vaporizes after each particle impact (computationally intensive).
3) Rewrite as an R notebook.
4) Change the multi-plotting functions to tidyverse plots.
5) Add constraints from the literature on the hydration and temperature of accreting material (e.g. hydrodynamic escape, Bierson & Nimmo (2020). ApJ, 897(2), L43. https://doi.org/10.3847/2041-8213/aba11a).
6) Stop saving `AccretR_result` and the figures in the workspace, where they overwrite objects with the same names.

Possible later additions:
1) Stable isotope reservoirs that change during accretion.
2) A graphical user interface.
