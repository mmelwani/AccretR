test_that("the Europa2021 recipe is the same as its settings passed one by one", {
  expect_identical(run_case(list(recipe = "Europa2021"), bootstrap_n = 10, cores = 2, seed = 1),
                   run_case(europa_2021_recipe(), bootstrap_n = 10, cores = 2, seed = 1))
})

test_that("arguments in the call take priority over the recipe", {
  changed <- list(body = "Enceladus", material_prob_type = "mass", seed_radius_m = 20)
  expected <- run_case(modifyList(europa_2021_recipe(), changed), bootstrap_n = 4, cores = 1, seed = 1)
  expect_identical(run_case(c(list(recipe = "Europa2021"), changed), bootstrap_n = 4, cores = 1, seed = 1), expected)
  # The same, with `body` given by position.
  expect_identical(numeric_results(run_accretr("Enceladus", recipe = "Europa2021", material_prob_type = "mass", seed_radius_m = 20, bootstrap_n = 4, cores = 1, seed = 1)), expected)
})

test_that("an unknown recipe is rejected", {
  for (bad_recipe in list("Europa", 1, c("Europa2021", "Europa2021"))) {
    expect_error(run_accretr(recipe = bad_recipe), "Unknown recipe")
  }
})

test_that("a size function can use an object from the user's workspace", {
  assign("largest_share", 0.5, envir = globalenv())
  on.exit(rm("largest_share", envir = globalenv()))
  from_workspace <- eval(quote(function(r) runif(1, 0.1*r, largest_share*r)), globalenv())
  run <- function(size) numeric_results(run_accretr(body = "Enceladus", particle_radius_fn = size, bootstrap_n = 4, cores = 2, seed = 1))
  expect_identical(run(from_workspace), run(runaway_growth))
})
