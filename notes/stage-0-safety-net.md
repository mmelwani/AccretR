# Stage 0: safety net

**Aim.** Make runs repeatable and testable before any physics changes. No scientific result changes, so there is no new equation.

**What was added**

- `seed` argument. Each body gets its own L'Ecuyer-CMRG random stream, so results do not depend on `cores`.
- Workers stop, and the random number generator, `foreach` backend and print sink are put back, on success and on error. v2.0.0 left workers running after an error. After every run it also left a stopped cluster registered, which broke the user's next `%dopar%` loop.
- Tests, saved v2.0.0 results and a GitHub Actions check.

**Expected results, set before the tests were run**

| Check | Expected | Source |
|---|---|---|
| Same seed on 1 and 3 cores | Identical | Definition of a repeatable run |
| Seven small runs against v2.0.0 | Relative error below 1e-9 | Rounding between machines only |
| 2021 Europa recipe, 300 bodies, maximal water | 3.57 ± 0.21 mean, 0.63 ± 0.15 spread (wt. %) | Separate unseeded v2.0.0 run; limits are four standard errors |

**Measured** (R 4.3.3, seed 2021): 3.55 ± 0.62 wt. %, against 3.5 ± 0.6 in Melwani Daswani et al. (2021). All seven reference runs matched v2.0.0 with zero error.

**Left as it was.** `AccretR()` still puts its result and plots in the global environment, attaches its packages and writes two PNG files. Those are outputs that existing scripts may use.
