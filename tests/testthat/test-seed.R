test_that("a seed gives identical results on 1 and 3 cores", {
  case <- c(europa_2021_recipe(), list(bootstrap_n = 10, seed = 42))
  expect_identical(run_case(case, cores = 1), run_case(case, cores = 3))
})

test_that("different seeds, and no seed, give different results", {
  runs <- list(quick_run(cores = 2, seed = 1), quick_run(cores = 2, seed = 2), quick_run(cores = 2), quick_run(cores = 2))
  masses <- vapply(runs, function(run) run[["Mean total body mass (kg)"]], numeric(1))
  expect_length(unique(masses), 4)
})

test_that("bodies in one seeded run differ from each other", {
  expect_gt(quick_run(cores = 2, seed = 1)[["Standard deviation total body mass (kg)"]], 0)
})

test_that("the seeded result does not depend on the session's random number generator", {
  expected <- numeric_results(quick_run(cores = 2, seed = 1))
  old_kind <- RNGkind("Wichmann-Hill", "Box-Muller")
  on.exit(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
  expect_identical(numeric_results(quick_run(cores = 2, seed = 1)), expected)
})

test_that("a random argument follows the session's set.seed(), not `seed`", {
  run_with_random_disk <- function(session_seed, cores) {
    set.seed(session_seed)
    numeric_results(quick_run(T_nebula = runif(1, 50, 150), cores = cores, seed = 1))
  }
  expect_identical(run_with_random_disk(5, cores = 1), run_with_random_disk(5, cores = 3))
  expect_false(identical(run_with_random_disk(5, cores = 1), run_with_random_disk(6, cores = 1)))
})

test_that("an invalid seed is rejected", {
  for (bad_seed in list("1", 1.5, c(1, 2), NA_real_, Inf, 1e10)) {
    expect_error(quick_run(cores = 1, seed = bad_seed), "seed must be")
  }
})
