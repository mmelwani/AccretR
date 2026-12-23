# Maximal water

Maximal water is now limited by oxygen as well as hydrogen. v2.0.0 counted hydrogen only, so pure comet 67P came out at 100.8 wt. % water.

## Equation

W = min( H × M(H₂O) / (2 M(H)), O × M(H₂O) / M(O) )

W, H and O are in wt. % of the whole body. The molar masses are M(H) = 1.00794, M(O) = 15.999 and M(H₂O) = 18.01488 g/mol, as already used in `AccretR.R`. The equation is the stoichiometry of H₂O and applies to any composition, so it needs no range warning.

## Limits

- All oxygen counts as available, including the oxygen in silicates and oxides. The result is therefore an upper bound, and the water that a body can release is lower.
- The limit applies to the whole body, so spare hydrogen in one material can combine with oxygen from another.
- Comet 67P in this note has the composition of v2.0.0, now stored as `Comet_67P_2021`. Hydrogen sets the limit for the current compositions in `comet-67p-composition.md`.

## Hand calculations

| Material | From H (wt. %) | From O (wt. %) | Maximal water (wt. %) |
|---|---|---|---|
| CI | 17.93 | 52.63 | 17.93 |
| CM | 12.76 | 49.63 | 12.76 |
| CV | 2.56 | 42.77 | 2.56 |
| CO | 0.63 | 42.31 | 0.63 |
| CK | 2.55 | 44.82 | 2.55 |
| CR | 2.85 | 44.23 | 2.85 |
| Comet 67P | 100.83 | 45.77 | 45.77 |
| Water ice | 100.01 | 100.00 | 100.00 |

The chondrite and comet rows use the compositions of v2.0.0, which the 2021 recipe keeps. The values for the current compositions are in `nickel-chromium-manganese-phosphorus.md` and `comet-67p-composition.md`.
