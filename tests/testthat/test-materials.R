materials_file <- normalizePath(test_path("..", "..", "AccretR_materials.csv"))
script_file <- normalizePath(test_path("..", "..", "AccretR.R"))
data_file <- AccretR_read_materials(materials_file)

# Copied from AccretR.R in v2.0.0, commit f599d99.
v2_materials <- list(
  CI_composition = c(2.006,3.543,9.714,0.855,10.895,5.448,0.928,19.000,46.737,0.505,0.057,0.012,0.300,1570,500),
  CM_composition = c(1.428,2.244,11.733,1.153,12.957,2.755,1.316,21.731,44.073,0.398,0.038,0.019,0.155,2270,500),
  CV_composition = c(0.287,0.544,14.679,1.725,16.116,2.258,1.889,24.123,37.980,0.349,0.037,0.005,0.008,2970,500),
  Comet_67P = c(11.283,26.814,0.985,0.178,10.434,1.789,0.082,6.035,40.652,0.696,0.031,0.001,1.021,533,1000),
  CO_composition = c(0.071,0.447,14.727,1.422,16.047,2.234,1.605,25.391,37.578,0.427,0.037,0.006,0.009,3100,500),
  CK_composition = c(0.285,0.224,14.942,1.494,16.060,1.728,1.728,23.379,39.802,0.315,0.029,0.005,0.008,2900,500),
  CR_composition = c(0.319,2.038,13.961,1.172,15.286,1.936,1.315,24.254,39.280,0.336,0.032,0.007,0.063,3110,500),
  Water_ice = c(11.191,0,0,0,0,0,0,0,88.809,0,0,0,0,916.9,1800)
)

# Source a script from another working directory, and return the materials it defines.
source_from <- function(folder, script, ...) {
  old_dir <- setwd(folder)
  on.exit(setwd(old_dir))
  loaded <- new.env(parent = globalenv())
  source(script, local = loaded, ...)
  mget(names(v2_materials), envir = loaded)
}

# A folder with a copy of AccretR.R, and of the data file if there are lines for it.
copy_of_code <- function(data_lines = NULL) {
  folder <- tempfile("accretr")
  dir.create(folder)
  file.copy(script_file, folder)
  if (!is.null(data_lines)) writeLines(data_lines, file.path(folder, "AccretR_materials.csv"), useBytes = TRUE)
  folder
}

test_that("every material is identical to v2.0.0", {
  expect_identical(mget(names(v2_materials), envir = globalenv()), v2_materials)
})

test_that("the elements of each material add up to 100 wt. %", {
  elements <- data_file[data_file$unit == "wt. %", ]
  totals <- tapply(elements$value, elements$material, sum)
  expect_length(totals, 8)
  expect_lt(max(abs(totals - 100)), 0.01)
})

test_that("every row has a source, and an uncertainty is blank or positive", {
  expect_named(data_file, c("material", "quantity", "value", "unit", "uncertainty", "source"))
  expect_identical(nrow(data_file), 120L)
  expect_true(all(nzchar(data_file$source)))
  expect_true(all(is.na(data_file$uncertainty) | data_file$uncertainty > 0))
})

test_that("AccretR.R finds its data file from any working directory", {
  folder <- copy_of_code(readLines(materials_file))
  relative <- file.path(basename(folder), "AccretR.R")
  expect_identical(source_from(tempdir(), file.path(folder, "AccretR.R")), v2_materials)
  expect_identical(source_from(tempdir(), relative), v2_materials)
  expect_identical(source_from(tempdir(), relative, chdir = TRUE), v2_materials)
  expect_identical(source_from(folder, "AccretR.R"), v2_materials)

  # The same when another script in a different folder sources it.
  outer <- tempfile(fileext = ".R")
  writeLines(sprintf("source(%s, local = TRUE)", deparse(file.path(folder, "AccretR.R"))), outer)
  expect_identical(source_from(dirname(script_file), outer), v2_materials)
})

test_that("a missing data file gives an error that names it", {
  # The working directory has a data file, which must not be used in place of the missing one.
  expect_error(source_from(dirname(materials_file), file.path(copy_of_code(), "AccretR.R")), "not found: .*AccretR_materials.csv. Keep AccretR_materials.csv in the same folder")
})

test_that("a damaged data file gives an error that names the material", {
  lines <- readLines(materials_file)
  iron <- grep("^CM,Fe,", lines)
  damaged <- list(
    missing_row = lines[-iron],
    repeated_row = c(lines, lines[iron]),
    blank_value = replace(lines, iron, "CM,Fe,,wt. %,,not confirmed"),
    wrong_unit = replace(lines, iron, "CM,Fe,0.21731,mass fraction,,not confirmed")
  )
  for (case in names(damaged)) {
    folder <- copy_of_code(damaged[[case]])
    expect_error(source_from(folder, "AccretR.R"), "must give CM exactly one value", info = case)
  }
  # The order of the rows does not matter.
  expect_identical(source_from(copy_of_code(c(lines[1], rev(lines[-1]))), "AccretR.R"), v2_materials)
})

test_that("a value out of range gives an error that names the material and quantity", {
  lines <- readLines(materials_file)
  bad_values <- list(c("Fe", "Inf"), c("Fe", "-Inf"), c("Fe", "NaN"), c("Fe", "-0.001"), c("density", "0"), c("density", "-1"), c("density", "Inf"), c("heat_capacity", "0"))
  for (bad in bad_values) {
    row <- grep(paste0("^CM,", bad[1], ","), lines)
    changed <- replace(lines, row, sub("^([^,]*,[^,]*),[^,]*,", paste0("\\1,", bad[2], ","), lines[row]))
    # R reads NaN as a missing value.
    message <- if (bad[2] == "NaN") "must give CM exactly one value" else paste0("out of range for CM: ", bad[1], "\\.")
    expect_error(source_from(copy_of_code(changed), "AccretR.R"), message, info = paste(bad, collapse = " "))
  }
})

test_that("a file saved by Excel as CSV UTF-8 reads the same", {
  # Excel adds a byte order mark and Windows line endings.
  excel_file <- tempfile(fileext = ".csv")
  original <- readBin(materials_file, "raw", file.size(materials_file))
  text <- gsub("\r?\n", "\r\n", rawToChar(original), useBytes = TRUE)
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(text)), excel_file)
  excel <- AccretR_read_materials(excel_file)
  expect_identical(excel, data_file)
  expect_identical(excel$source[excel$material == "Comet_67P" & excel$quantity == "density"], "P\u00e4tzold et al. (2016)")

  folder <- copy_of_code()
  file.copy(excel_file, file.path(folder, "AccretR_materials.csv"))
  expect_identical(source_from(folder, "AccretR.R"), v2_materials)
})
