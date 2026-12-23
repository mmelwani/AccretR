# Material data file

The compositions, densities and heat capacities of the eight materials move from `AccretR.R` to `AccretR_materials.csv`. No value changes, and the change adds no equation.

This note describes the file as first written. The chondrite compositions have changed since then, as described in `chondrite-compositions.md`, and Ni, Cr, Mn and P were added, as described in `nickel-chromium-manganese-phosphorus.md`.

## Format

The file has 120 rows, 15 for each material. The 15 quantities are the elements H, C, Mg, Al, Si, S, Ca, Fe, O, Na, K, Cl and N in wt. %, the density in kg/m^3 and the heat capacity in J/(kg K).

| Column | Content |
|---|---|
| `material` | CI, CM, CV, Comet_67P (now `Comet_67P_2021`), CO, CK, CR or Water_ice |
| `quantity` | Element symbol, `density` or `heat_capacity` |
| `value`, `unit` | The number used by the code, and its unit |
| `uncertainty` | In the same unit as the value, blank if unknown |
| `source` | Source as stated in v2.0.0, or "not confirmed" |

## Sources

- The sources are copied from the comment above the compositions in v2.0.0. They have not been checked against the papers.
- The comment names no source for water ice, so its 15 rows say "not confirmed".
- The comment gives four papers for the v2.0.0 composition of comet 67P, now stored as `Comet_67P_2021`, but does not say which element comes from which paper. All 13 element rows of that composition therefore list the four papers.
- The comment gives no uncertainties, so all 120 are blank.

## Limits

- AccretR does not use the uncertainties yet.
- `AccretR.R` no longer works by itself. It needs the data file in the same folder, and stops with an error if the file is missing.
- `source()` with a web address does not find the data file.
- `sys.source()`, `eval(parse())` and `source()` on a connection look for the data file only in the working directory.

## Expected results, set before the code was written

- All eight objects, such as `CI_composition`, are identical to those of v2.0.0, with zero tolerance.
- The elements of each material add up to 100 within 0.01 wt. %. By hand, comet 67P adds up to 100.001.
- `source()` gives the same objects from any working directory, with a relative path, an absolute path or `chdir = TRUE`.
- A file saved from Excel as "CSV UTF-8", which starts with a byte order mark, gives the same objects.
- A value that is infinite or negative stops with an error, and so does a density or heat capacity of zero.
- The comparison with v2.0.0 results passes with no change to its tolerance or its list of changed quantities.

## Measured results

With R 4.3.3, `tests/testthat/test-materials.R` gives 29 passes. All eight objects are identical to v2.0.0, and the largest departure from 100 wt. % is 0.001. The seven v2.0.0 comparison runs pass with their tolerance and list of changed quantities as before.
