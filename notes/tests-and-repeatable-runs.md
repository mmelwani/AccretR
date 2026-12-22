# Tests and repeatable runs

AccretR v2.0.0 had no tests and no way to repeat a run exactly, so an unintended change in its results could go unnoticed. This change adds both. It introduces no new equation and changes no scientific result.

## What was added

- The `seed` argument gives each body its own L'Ecuyer-CMRG random stream, so results do not depend on `cores`.
- `AccretR()` now stops its workers and restores the random number generator, the `foreach` backend and the print sink, even after an error. v2.0.0 left the workers running after an error. It also left a stopped cluster registered after every run, which made the next `%dopar%` loop in the session fail.
- The tests compare results with saved v2.0.0 output and run on GitHub for every pull request.

## Expected results, set before the tests were run

| Check | Expected | Basis |
|---|---|---|
| Same seed on 1 and 3 cores | Identical | Definition of a repeatable run |
| Seven small runs against v2.0.0 | Relative error below 1e-9 | Allows for rounding differences between machines |
| Maximal water, 2021 Europa recipe, 300 bodies | Mean 3.57 ± 0.21 wt. %, standard deviation 0.63 ± 0.15 wt. % | Separate unseeded v2.0.0 run, with limits of four standard errors |

## Measured results

With R 4.3.3 and seed 2021, the Europa recipe gave 3.55 ± 0.62 wt. % maximal water. Melwani Daswani et al. (2021) published 3.5 ± 0.6 wt. %. All seven small runs matched v2.0.0 with zero error.

## Unchanged behavior

`AccretR()` still writes its result and plots to the global environment, attaches its packages and saves two PNG files, because existing scripts may use them.
