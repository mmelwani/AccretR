reference <- read.csv(test_path("reference", "v2.0.0.csv"))

# Results changed on purpose since v2.0.0, with the note that explains each change. Everything else must still match.
statistics <- c("Median", "Mean", "Standard deviation")
changed_on_purpose <- c(
  paste(statistics, "accretion energy (J)"), # notes/accretion-energy.md
  paste(statistics, "temperature difference at body surface over accretion disk temperature (K)"), # Withdrawn, notes/surface-temperature.md
  paste(statistics, "surface temperature with evaorative cooling (K)") # Replaced by the quantity below, notes/surface-temperature.md
)

added_on_purpose <- paste(statistics, "surface temperature, upper limit without radiation (K)")
# Added in notes/nickel-chromium-manganese-phosphorus.md. The v2.0.0 materials have no value for these elements, so the results must be NA.
optional_elements <- c("Ni", "Cr", "Mn", "P")
no_value_in_v2 <- paste(rep(statistics, 4), rep(optional_elements, each = 3), "wt. %")
share_in_v2 <- paste("Mean mass share without", optional_elements, "value (%)")

test_that("every reference case has saved v2.0.0 results", {
  expect_setequal(unique(reference$case), names(reference_cases()))
})

for (case_name in names(reference_cases())) {
  test_that(paste("results match v2.0.0:", case_name), {
    saved <- reference[reference$case == case_name, ]
    result <- run_case(reference_cases()[[case_name]], cores = 2)
    expect_true(all(changed_on_purpose %in% saved$quantity))
    expect_true(all(added_on_purpose %in% names(result)))
    expect_true(all(is.na(result[no_value_in_v2])))
    expect_equal(unname(result[share_in_v2]), rep(100, 4))
    saved <- saved[!saved$quantity %in% changed_on_purpose, ]
    result <- result[!names(result) %in% c(changed_on_purpose, added_on_purpose, no_value_in_v2, share_in_v2)]
    expect_named(result, saved$quantity)
    # Each value is checked by itself, because expect_equal() on the whole vector would let body mass (1e22 kg) hide every other error.
    # 1e-9 allows for rounding differences between machines and nothing more.
    relative_error <- abs(unname(result) - saved$value)/abs(saved$value)
    expect_lt(max(relative_error), 1e-9)
  })
}
