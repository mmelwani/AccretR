# AccretR: A planetary accretion and composition code in R

**Current release: v2.0.0 "Banana"**

AccretR is a Monte Carlo code that calculates the mass, radius and bulk composition of a planetary body as it accretes along a specified growth track. Accretion can be orderly/hierarchical, runaway, or random. The model tracks the concentrations of H, C, N, O, Na, Mg, Al, Si, P, S, Cl, K, Ca, Cr, Mn, Fe and Ni. It also calculates accretional heat, and the maximal water content, which is limited by the available H or O.

The code can build Jupiter's moon Europa, Saturn's moons Titan and Enceladus, the dwarf planet Ceres, and generic ocean-world/telluric-world super-Earths, from carbonaceous chondrites (primitive meteorites, in the groups CI, CM, CR, CK, CO and CV), cometary material (using comet 67P/Churyumov-Gerasimenko), and pure water ice. Their compositions, densities and heat capacities are in `AccretR_materials.csv`.

## How the model works

1. A body starts as a small seed, and particles are added to it. The user chooses the size of the particles.
2. Each particle is made of one material, such as CM chondrite or ice, picked at random. The user sets the probability of each material.
3. After each particle, the radius of the body is calculated from its mass with a growth track, which is an equation that relates mass to radius for each type of body. The density of the body therefore follows from the growth track and does not depend on the materials.
4. The body is complete when it reaches its final radius, which is the measured radius for the moons and Ceres, for example 1,560.8 km for Europa, and twice the radius of the Earth for the super-Earths. Its composition is the sum of its particles.
5. Many bodies are built in this way. Their mean is the expected composition, and their standard deviation shows how much it varies by chance. This variation is larger for large particles, because fewer of them make up a body. It does not include the uncertainty of the material compositions.

The maximal water content is the water that would form if all the hydrogen of the body combined with its oxygen. A real body has less, because some hydrogen and oxygen stay in rock and organic matter.

## Requirements

R packages: `foreach`, `iterators`, `parallel`, `doParallel`, `plyr`, `ggplot2`, `scales`.

```r
install.packages(c("foreach", "iterators", "doParallel", "plyr", "ggplot2", "scales"))
```

## Usage

Keep `AccretR.R` and `AccretR_materials.csv` in the same folder. Source `AccretR.R` in R or RStudio and call `AccretR()` with the arguments for the scenario.

```r
source("AccretR.R")

# Default scenario: generic 50/50 water-ice/CI-chondrite "OceanWorld", 100 bootstrap runs.
result <- AccretR()

# Europa built from a custom mix of CI + CM chondrites + comet 67P material,
# with each probability equal to 1/(distance from Jupiter in AU)^2, as in Melwani Daswani et al. (2021),
# https://doi.org/10.1029/2021GL094143. The CI and CM formation distances are from Desch et al. (2018),
# https://doi.org/10.3847/1538-4365/aad95f. The comet is assumed to form 15 to 30 AU from the Sun.
result <- AccretR(body = "Europa",
                   material_list = list(list("CI", CI_composition), list("CM", CM_composition), list("Comet", Comet_67P_ice_rich)),
                   material_prob = c(6.94e-3, 1.73, runif(1, 1.37e-3, 6.94e-3)),
                   bootstrap_n = 100)

# Europa recipe of Melwani Daswani et al. (2021), with seven materials.
result <- AccretR(recipe = "Europa2021", bootstrap_n = 300)
```

The two Europa examples are different models. The recipe `"Europa2021"` uses the chondrite and comet compositions of the 2021 model and reproduces its published maximal water of 3.5 ± 0.6 wt. %. With the current default compositions, the same seven-material mix gives 3.40 ± 0.48 wt. %. The mix of CI, CM and comet leaves out CV, CO, CK and CR chondrites, which contain less hydrogen, so it gives about 10.3 wt. %.

`AccretR()` returns a named list of summary statistics (median, mean and standard deviation of elemental wt. %, maximal H2O wt. %, particle count, body radius, mass and density, accretion energy, and an upper limit on surface temperature without radiation). It also saves two ggplot2 figures, one with composition histograms and one with body property histograms. By default it also writes a text summary of the result to `AccretR_output_<body>.txt`.

The surface temperature is not realistic, above all for the super-Earths, because the equation includes no radiation and no melting or vaporization of rock. The default OceanWorld mix with runaway growth gives about 85,000 K. The limit applies to impacts at orbital speed, with an energy of GM/(2R) per kilogram, whereas the accretion energy assumes impacts at escape velocity, or GM/R.

### Arguments

| Argument | Description | Default |
|---|---|---|
| `body` | Preset name: one of `"Europa"`, `"Titan"`, `"Enceladus"`, `"Ceres"`, `"OceanWorld"`, `"TelluricWorld"`. Each preset sets both the growth track and the termination radius. | `"OceanWorld"` |
| `material_list` | List of `list(name, composition_vector)` building blocks to accrete from (e.g. `CI_composition`, `CM_composition`, `Comet_67P_ice_rich`, `Comet_67P_dust_rich`, `Water_ice`). `AccretR_materials.csv` lists the full set. | 50/50 water ice + CI chondrite |
| `material_prob` | Fraction of each entry of `material_list`, by number of particles or by mass (see `material_prob_type`). Must be the same length as `material_list`. Normalized automatically. | `c(0.5, 0.5)` |
| `seed_radius_m` | Starting ("seed") body radius, in meters. | `500` |
| `T_nebula` | Nebula/circumplanetary disk temperature, in Kelvin, used for the surface temperature, from Lunine and Stevenson (1982). | `30` |
| `particle_radius_fn` | `function(total_body_radius, n)` returning the radii of the next `n` accreting particles in meters. A function without the argument `n` must return one radius, and is slower for small particles. Default is "Type D" (100 km embryos ± 50%, appropriate for super-Earths). Other options given in `AccretR.R`: Type A (fastest, runaway growth proportional to body radius), Type B (Galilean-satellite-scale impactors, about 45 minutes for each Europa), Type C (dehydrated Europa-building pebbles, not feasible, because a Europa needs about 10²⁰ particles). | Type D |
| `bootstrap_n` | Number of full-body Monte Carlo realizations to run for statistics. | `100` |
| `cores` | Number of parallel workers to use. | all detected cores minus 1 |
| `out_file` | Path to write a text summary of the result list. `NULL` names the file from `body`, and `NA` writes no file. | `NULL` |
| `seed` | Whole number that makes a run repeatable, for any number of `cores`. `NULL` gives a different result every run. | `NULL` |
| `material_prob_type` | `"number"`: `material_prob` is the fraction of particles made of each material, so dense materials supply more of the mass. For example, equal numbers of ice and CI particles give 37% ice by mass. `"mass"`: `material_prob` is the fraction of the accreted mass, averaged over many particles. | `"number"` |
| `recipe` | Name of a published recipe. `"Europa2021"` sets the body, materials, fractions, a 10 m seed body and runaway growth. Arguments given in the call take priority over the recipe. | `NULL` |

Passing an unknown `body`, `recipe` or `material_prob_type`, or a `material_prob` whose length doesn't match `material_list`, stops the run with an error that names the problem.

### Material data

`AccretR_materials.csv` has one row for each material and quantity, with columns for the value, unit, uncertainty and source. The quantities are 17 elements, density and heat capacity.

- The chondrite compositions are from Lodders et al. (2025) for CI and Lodders (2021) for the others, scaled to 100 wt. % over the 17 elements. `notes/chondrite-compositions.md` lists the exceptions and the limits. For example, published hydrogen in CK chondrites ranges from 0.11 to 0.48 wt. %.
- `Comet_67P_ice_rich` has 3 parts dust to 1 part ice by mass, and `Comet_67P_dust_rich` has 7 parts dust to 1 part ice. `Comet_67P_ice_rich` is the icier end of the range of 3 to 7 in Pätzold et al. (2019), and is still mostly dust. Both use the element ratios of Rubin et al. (2019). Their P and Cl are lower limits because the dust has no values, and the code does not warn about this. The name `Comet_67P` of v2.0.0 no longer exists. `AccretR_material(AccretR_materials, "Comet_67P_2021")` returns its composition. `notes/comet-67p-composition.md` gives the sources and limits.
- The rows whose material ends in `_2021` are the chondrite and comet compositions of v2.0.0, which the recipe `"Europa2021"` uses. `AccretR_material(AccretR_materials, "CM_2021")` returns one of them.
- The chondrite heat capacities are a constant 500 J/(kg K), rounded from measurements between 77 and 300 K for CM, CV, CO and CR, and assumed for CI and CK. Heat capacity rises with temperature, so the constant value overestimates the surface temperature of bodies that become warmer than about 300 K, and underestimates that of colder bodies. `notes/chondrite-compositions.md` gives the sources.
- The other sources are those stated in v2.0.0 and have not yet been checked against the papers. "not confirmed" means that v2.0.0 stated no source.
- Ni, Cr, Mn and P may be missing, as Ni is for comet 67P and all four are for the `_2021` rows. Other values may not.
- Only CI elements and the comet density have uncertainties in the file, and AccretR does not use them yet. The large uncertainties of the comet elements are in `notes/comet-67p-composition.md`. Any other blank uncertainty is unknown.

`source("AccretR.R")` reads the file into objects such as `CI_composition` and `Comet_67P_ice_rich`. It works from any working directory, for example `source("path/to/AccretR.R")`, and stops with an error if the data file is missing. `sys.source()`, `eval(parse())` and `source()` on a connection look for the data file only in the working directory. `source()` with a web address does not find it.

### Materials without Ni, Cr, Mn or P

A material passed to `material_list` has either 15 numbers (H, C, Mg, Al, Si, S, Ca, Fe, O, Na, K, Cl, N, density and heat capacity) or 19, with Ni, Cr, Mn and P last. `NA` marks a missing value of these four, and a material with 15 numbers has none of them.

- If only some materials in the mix have a value for an element, its result is a lower limit, and the other elements are slightly too high. A warning names the materials and their share of the mass, and the result includes that share, for example `Mean mass share without Ni value (%)`.
- If no material has a value, the result is `NA`. This is the case for the recipe `"Europa2021"`.

### Repeatable runs

With `seed`, a run gives the same result every time, for any number of `cores`:

```r
result <- AccretR(body = "Europa", seed = 2021)
```

`seed` does not apply to random numbers in the arguments themselves, such as `runif()` inside `material_prob` above, because R draws those in the calling session. Call `set.seed()` before `AccretR()` to make them repeatable as well.

### Running on an HPC

The code has been run successfully on the Texas Advanced Computing Center (TACC) Stampede2 HPC (https://www.tacc.utexas.edu/systems/stampede2).

## Tests

The tests need the `testthat` and `png` packages. From the repository folder:

```sh
Rscript tests/testthat.R
```

The tests compare results with the v2.0.0 output saved in `tests/testthat/reference/`. They also run on GitHub for every pull request.

## Planned changes

1) Make the timing of accretion adjustable, so that the rate of radiative loss of accretional heat can change.
2) Calculate how much of the maximal water reservoir melts and vaporizes after each particle impact (computationally intensive).
3) Rewrite as an R notebook.
4) Change the multi-plotting functions to tidyverse plots.
5) Add constraints from the literature on the hydration and temperature of accreting material (e.g. hydrodynamic escape, Bierson & Nimmo (2020). ApJ, 897(2), L43. https://doi.org/10.3847/2041-8213/aba11a).

Possible later additions:
1) Stable isotope reservoirs that change during accretion.
2) A graphical user interface.
