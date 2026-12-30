# AccretR 2.0.0.9000 (development version)

This file starts with the changes below. Earlier changes since version 2.0.0 are in the commit history.

- **Results with CK chondrites change.** The default hydrogen of `CK_composition` is now 0.013 wt. %, measured in the meteorite Karoonda by Vacher et al. (2020). It was 0.285 wt. %, a value for CV chondrites. The other elements of `CK_composition` are up to 1% higher, so that the total stays 100 wt. %. The 2021 mix with the current compositions now gives 2.75 wt. % maximal water instead of 3.39. The recipe `"Europa2021"` has its own compositions and does not change.
- The new argument `vary_hydrogen` of `AccretR()` draws the hydrogen of the materials for every body from its uncertainty. For CI and CM chondrites, the range includes the results of two laboratories that disagree. `?hydrogen_uncertainty` explains the option. The default is `FALSE`.
- The new function `AccretR_supply_delivery()` sets the mix of every body from the mass of each reservoir of material and the share of it that reached the moon. `?material_mixes` explains it.
- `AccretR_distance_rule()` is now called `AccretR_jupiter_distance_rule()`, because the rule is only for the moons of Jupiter. Its results do not change. For the moons of other planets, use `AccretR_supply_delivery()` with inputs for that planet. The old name was never part of a release and no longer works.
