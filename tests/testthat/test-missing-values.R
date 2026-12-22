# Ni, Cr, Mn and P, which a material may lack. Expected values are the hand calculations in notes/nickel-chromium-manganese-phosphorus.md.
elements <- c("Ni", "Cr", "Mn", "P")
mean_of <- function(result, elements) unlist(result[paste("Mean", elements, "wt. %")], use.names = FALSE)
share_of <- function(result, elements) unlist(result[paste("Mean mass share without", elements, "value (%)")], use.names = FALSE)

# Run and collect the warnings.
run_with_warnings <- function(...) {
  warnings <- character(0)
  result <- withCallingHandlers(run_accretr(body = "Europa", cores = 2, seed = 1, ...), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(result = result, warnings = warnings)
}

CI_13_elements <- v2_materials$CI_composition
half_and_half <- list(list("CM", CM_composition), list("My CI", CI_13_elements))

test_that("elements are lower limits when half of the mass has no value", {
  out_file <- tempfile()
  run <- run_with_warnings(material_list = half_and_half, material_prob = c(0.5, 0.5), material_prob_type = "mass", bootstrap_n = 20, out_file = out_file)
  share <- share_of(run$result, elements)
  expect_lt(max(abs(share - 50)), 5)
  expect_equal(share, rep(share[1], 4))
  expect_equal(mean_of(run$result, elements), c(1.252, 0.310, 0.170, 0.098)*(1 - share[1]/100), tolerance = 1e-4)
  # The 17 elements still add up to 100 wt. %.
  all_elements <- c("H", "C", "Mg", "Al", "Si", "S", "Ca", "Fe", "O", "Na", "K", "Cl", "N", elements)
  expect_equal(sum(mean_of(run$result, all_elements)), 100)

  # One warning for the 20 bodies, with the material, the elements and the share.
  expect_length(run$warnings, 1)
  for (element in elements) expect_match(run$warnings, paste0(element, ": no value for My CI (", signif(share[1], 3), "% of the mass on average)"), fixed = TRUE)
  expect_true(any(grepl("Mean mass share without Ni value (%)", readLines(out_file), fixed = TRUE)))
})

test_that("an element is NA when no material has a value for it", {
  run <- run_with_warnings(material_list = list(list("My CI", CI_13_elements)), material_prob = 1, bootstrap_n = 2)
  expect_true(all(is.na(mean_of(run$result, elements))))
  expect_equal(share_of(run$result, elements), rep(100, 4))
  expect_length(run$warnings, 0)
  expect_equal(mean_of(run$result, "Fe"), 19.000, tolerance = 1e-4)
})

test_that("a material can have only some of the four values", {
  nickel_and_chromium <- replace(CM_composition, 18:19, NA)
  known <- sum(CM_composition[c(1:13, 16:17)])

  run <- run_with_warnings(material_list = list(list("Part", nickel_and_chromium)), material_prob = 1, bootstrap_n = 2)
  expect_equal(mean_of(run$result, elements), c(100*c(1.252, 0.310)/known, NA, NA), tolerance = 1e-6)
  expect_equal(share_of(run$result, elements), c(0, 0, 100, 100))
  expect_length(run$warnings, 0)

  # Mixed with a complete material, only Mn and P are lower limits.
  run <- run_with_warnings(material_list = list(list("CM", CM_composition), list("Part", nickel_and_chromium)), material_prob = c(0.5, 0.5), bootstrap_n = 4)
  share <- share_of(run$result, elements)
  expect_equal(share[1:2], c(0, 0))
  expect_true(all(share[3:4] > 0 & share[3:4] < 100))
  expect_length(run$warnings, 1)
  expect_match(run$warnings, "Mn: no value for Part")
  expect_no_match(run$warnings, "Ni:|Cr:|CM")
})

test_that("ice has no Ni, Cr, Mn or P and gives no warning", {
  run <- run_with_warnings(material_list = list(list("Ice", Water_ice), list("CM", CM_composition)), material_prob = c(0.5, 0.5), bootstrap_n = 4)
  expect_equal(share_of(run$result, elements), rep(0, 4))
  expect_length(run$warnings, 0)
  # Every element except H and O comes from the CM, so its ratio to iron is that of the CM.
  expect_equal(mean_of(run$result, "Ni")/mean_of(run$result, "Fe"), 1.252/21.138, tolerance = 1e-6)
})

test_that("a material with the wrong number of values, or a missing main element, is rejected", {
  expect_error(quick_run(cores = 1, material_list = list(list("Short", 1:13)), material_prob = 1), "'Short' must have 15 numbers .* or 19")
  expect_error(quick_run(cores = 1, material_list = list(list("Gap", replace(CI_13_elements, 8, NA))), material_prob = 1), "'Gap' has a missing value")
})
