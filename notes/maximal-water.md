# Maximal water

Maximal water is the water that would form if all the hydrogen of a body combined with its oxygen. The scarcer of the two elements sets the limit. Version 2.0.0 counted hydrogen only, which gave more than 100 wt. % water for pure comet 67P.

## Equation

W = min( H × M(H₂O) / (2 M(H)), O × M(H₂O) / M(O) )

W, H and O are in wt. % of the whole body. The molar masses are M(H) = 1.00794, M(O) = 15.999 and M(H₂O) = 18.01488 g/mol. The equation is the stoichiometry of H₂O and applies to any composition, so it needs no range warning.

## Limits

- All oxygen counts as available, including the oxygen in silicates and oxides. The result is therefore an upper bound, and the water that a body can release is lower.
- The limit applies to the whole body, so spare hydrogen in one material can combine with oxygen from another.

## Hand calculations

These values were calculated independently of the code. The tests compare most of them with its results.

| Material in `AccretR_materials.csv` | From H (wt. %) | From O (wt. %) | Maximal water (wt. %) |
|---|---|---|---|
| CI | 16.56 | 52.25 | 16.56 |
| CM | 10.29 | 47.84 | 10.29 |
| CV | 2.51 | 41.50 | 2.51 |
| CO | 0.89 | 41.09 | 0.89 |
| CK | 2.55 | 43.24 | 2.55 |
| CR | 3.76 | 44.28 | 3.76 |
| Comet_67P_ice_rich | 37.27 | 57.44 | 37.27 |
| Comet_67P_dust_rich | 29.92 | 51.52 | 29.92 |
| Water_ice | 100.01 | 100.00 | 100.00 |
| CM_2021 | 12.76 | 49.63 | 12.76 |
| Comet_67P_2021 | 100.83 | 45.77 | 45.77 |

Names that end in `_2021` are the compositions of the 2021 recipe. Oxygen sets the limit for `Comet_67P_2021` and, by 0.01 wt. %, for water ice. Hydrogen sets it for all the others.
