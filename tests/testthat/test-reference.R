reference <- read.csv(test_path("reference", "v2.0.0.csv"))

test_that("every reference case has saved v2.0.0 results", {
  expect_setequal(unique(reference$case), names(reference_cases()))
})

for (case_name in names(reference_cases())) {
  test_that(paste("results match v2.0.0:", case_name), {
    saved <- reference[reference$case == case_name, ]
    result <- run_case(reference_cases()[[case_name]], cores = 2)
    expect_named(result, saved$quantity)
    # Each value is checked by itself, because expect_equal() on the whole vector would let body mass (1e22 kg) hide every other error.
    # 1e-9 allows for rounding differences between machines and nothing more.
    relative_error <- abs(unname(result) - saved$value)/abs(saved$value)
    expect_lt(max(relative_error), 1e-9)
  })
}
