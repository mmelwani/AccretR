# Loops over the elements

`AccretR()` repeated the same lines for each of 13 elements when it added up mass, calculated statistics and drew histograms. Loops over the element columns replace them. This change adds no equation and alters no result.

## What changes in the code

- One 17-row matrix has the concentrations of every material, and one vector has the mass of each element in the body.
- Each body returns one row of numbers. The rows form a matrix, and one function calculates the median, mean and standard deviation of every column.
- One function, `AccretR_histogram()`, draws every histogram.
- The normalization to 100 wt. % is calculated once per body, after the last particle. Its earlier values were never used.

The order in which the random numbers are drawn stays the same. `AccretR()` still writes the same objects to the global environment under the same names.

## Expected results, set before the code was changed

| Check | Expected |
|---|---|
| Result list of every reference case, same seed, code before and after | `identical()`, apart from the elapsed time |
| Saved figures, same seed, code before and after | Every pixel equal |
| Existing tests | Pass without any change |
| Each histogram object in the global environment | Its data have the mean reported for that quantity |

The sum of the 17 masses is taken in the same order as before, because a different order changes the last digit.

## Limits

Material values used to pass through text with 15 significant digits. They no longer do, so a value given with more digits, such as `100/3`, can change results in the last digits. No value in `AccretR_materials.csv` has more than 5 digits.

## Measured results

These results are from R 4.3.3.

- The result lists before and after are identical in 12 cases: the seven reference cases, three mixes in which some materials lack elements, a run of one body, and the default OceanWorld mix with runaway growth. The warnings and the printed output files are the same as well.
- Both PNG files are identical byte for byte in all 12 cases.
- `AccretR.R` is shorter by 237 lines, from 727 to 490.
