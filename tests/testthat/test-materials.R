materials_file <- normalizePath(test_path("..", "..", "AccretR_materials.csv"))
script_file <- normalizePath(test_path("..", "..", "AccretR.R"))
data_file <- AccretR_read_materials(materials_file)
# The names of v2.0.0, with the two current comets in place of Comet_67P, and the two asteroids.
material_names <- c(setdiff(names(v2_materials), "Comet_67P"), "Comet_67P_ice_rich", "Comet_67P_dust_rich", "Ryugu", "Bennu")

# Source a script from another working directory, and return the materials it defines.
source_from <- function(folder, script, ...) {
  old_dir <- setwd(folder)
  on.exit(setwd(old_dir))
  loaded <- new.env(parent = globalenv())
  source(script, local = loaded, ...)
  mget(material_names, envir = loaded)
}

# A folder with a copy of AccretR.R, and of the data file if there are lines for it.
copy_of_code <- function(data_lines = NULL) {
  folder <- tempfile("accretr")
  dir.create(folder)
  file.copy(script_file, folder)
  if (!is.null(data_lines)) writeLines(data_lines, file.path(folder, "AccretR_materials.csv"), useBytes = TRUE)
  folder
}

# The materials that helper-accretr.R loaded.
loaded_materials <- mget(material_names, envir = globalenv())
chondrites <- c("CI", "CM", "CV", "CO", "CK", "CR")

test_that("the 2021 chondrites, 2021 comet and water ice are identical to v2.0.0", {
  for (name in chondrites) {
    expect_identical(AccretR_material(data_file, paste0(name, "_2021")), c(v2_materials[[paste0(name, "_composition")]], rep(NA, 4)), info = name)
  }
  # Ice contains no Ni, Cr, Mn or P.
  expect_identical(AccretR_material(data_file, "Comet_67P_2021"), c(v2_materials$Comet_67P, rep(NA, 4)))
  expect_identical(Water_ice, c(v2_materials$Water_ice, rep(0, 4)))
})

test_that("the v2.0.0 name of comet 67P is gone, so an old script stops with an error", {
  expect_false(exists("Comet_67P"))
  expect_error(AccretR_material(data_file, "Comet_67P"))
})

test_that("the default chondrites match the published tables, scaled to 100 wt. % over 17 elements", {
  # Concentrations in ppm. CI: Lodders et al. (2025), Table 4. Others: Lodders (2021), Table 1, except CM and CR chlorine from Clay et al. (2017).
  published <- list(
    #     H,     C,     Mg,     Al,    Si,     S,     Ca,    Fe,     O,      Na,   K,   Cl,  N,    Ni,    Cr,   Mn,   P
    CI = c(18598, 37813, 95600,  8470,  106600, 51800, 9148,  185000, 465700, 4960, 544, 717, 1965, 11180, 2616, 1936, 989),
    CM = c(11500, 23200, 119000, 11400, 132000, 30000, 12000, 211000, 424100, 4000, 410, 190, 1120, 12500, 3090, 1700, 980),
    CV = c(2800,  4900,  147000, 16900, 159000, 21200, 18000, 236000, 367800, 3400, 310, 280, 260,  14000, 3600, 1470, 1100),
    CO = c(1000,  4900,  145000, 14000, 158000, 21800, 15700, 248000, 364200, 4050, 360, 290, 370,  14100, 3550, 1640, 1150),
    CR = c(4200,  12600, 136700, 11900, 150000, 16000, 13400, 237700, 392700, 2500, 310, 70,  600,  13600, 3640, 1730, 840)
  )
  elements <- c(1:13, 16:19)
  for (name in names(published)) {
    expected <- round(100*published[[name]]/sum(published[[name]]), 3)
    expect_equal(loaded_materials[[paste0(name, "_composition")]][elements], expected, tolerance = 1e-9, info = name)
  }
  # CK hydrogen stays at 0.285 wt. %, and the other 16 elements fill the rest.
  CK <- c(1000, 146000, 15300, 158000, 16000, 16300, 235000, 382600, 3200, 350, 230, 60, 13200, 3620, 1440, 1100)
  expect_equal(CK_composition[elements], c(0.285, round((100 - 0.285)*CK/sum(CK), 3)), tolerance = 1e-9)

  CI_sd <- c(1719, 6600, 3000, 480, 4000, 4600, 554, 6000, 8000, 512, 41, 110, 970)
  expect_equal(data_file$uncertainty[data_file$material == "CI"], c(round(100*CI_sd/sum(published$CI), 3), NA, NA, round(100*c(300, 116, 153, 89)/sum(published$CI), 3)), tolerance = 1e-9)
})

test_that("comet 67P matches the published ratios of dust and ice", {
  # Atoms per O atom from Rubin et al. (2019), Table 3. Dust sulfur is half of dust iron, as assumed by Bardyn et al. (2017).
  #                   H,     C,      Mg,     Al,      Si,    S,        Ca,    Fe,     O, Na,     K,       Cl,      N,       Cr,      Mn,      P
  atomic_weight <- c(1.008, 12.011, 24.305, 26.982,  28.085, 32.06,    40.078, 55.845, 15.999, 22.990, 39.098, 35.45, 14.007, 51.996, 54.938, 30.974)
  ice <- c(          1.75,  0.0829, 0,      0,       0,     0.0155,   0,     0,      1, 0,      0,       1.19e-4, 0.00851, 0,       0,       0.92e-4)
  dust <- c(         0.99,  1,      0.0211, 0.00321, 0.184, 0.0526/2, 0.001, 0.0526, 1, 0.0147, 3.89e-4, 0,       0.0347,  4.89e-4, 7.89e-4, 0)
  weight_percent <- function(atoms) 100*atoms*atomic_weight/sum(atoms*atomic_weight)
  comet <- function(dust_to_ice) (dust_to_ice*weight_percent(dust) + weight_percent(ice))/(1 + dust_to_ice)
  elements <- c(1:13, 17:19)
  expect_lt(max(abs(Comet_67P_ice_rich[elements] - comet(3))), 0.00051)
  expect_lt(max(abs(Comet_67P_dust_rich[elements] - comet(7))), 0.00051)
  for (material in list(Comet_67P_ice_rich, Comet_67P_dust_rich)) expect_identical(material[14:16], c(538, 1000, NA))
})

test_that("Ryugu and Bennu match the published tables, scaled to 100 wt. % over 17 elements", {
  # Concentrations in ppm. Ryugu: Yokoyama et al. (2025), Table 1, with 2 sigma. Bennu: Wang et al. (2027), Table 7, except O, Si and Cl from Yurimoto et al. (2026), Table 1, with 1 sigma.
  published <- list(
    #         H,     C,     Mg,     Al,   Si,     S,     Ca,    Fe,     O,      Na,   K,   Cl,  N,    Ni,    Cr,   Mn,   P
    Ryugu = c(10291, 44928, 110722, 9131, 125520, 57013, 13908, 199692, 395000, 6099, 522, 776, 1454, 11873, 2681, 2489, 1302),
    Bennu = c(9100,  40900, 104279, 9069, 134100, 66725, 9599,  198433, 391000, 5968, 618, 840, 2277, 11853, 2880, 2040, 1103)
  )
  one_sigma <- list(
    Ryugu = c(85, 1702, 633, 64, 738, 259, 151, 1091, 2844, 54, 8, 21, 17, 68, 20, 17, 19)/2,
    Bennu = c(300, 361, 4198, 626, 700, 1223, 782, 11466, 3000, 323, 69, 20, 142, 737, 310, 108, 91)
  )
  density <- list(Ryugu = c(1790, 310), Bennu = c(1640, 110))
  elements <- c(1:13, 16:19)
  for (name in names(published)) {
    total <- sum(published[[name]])
    expect_equal(loaded_materials[[name]][elements], round(100*published[[name]]/total, 3), tolerance = 1e-9, info = name)
    expect_identical(loaded_materials[[name]][14:15], c(density[[name]][1], 500), info = name)
    uncertainty <- data_file$uncertainty[data_file$material == name]
    expect_equal(uncertainty[elements], round(100*one_sigma[[name]]/total, 4), tolerance = 1e-9, info = name)
    expect_identical(uncertainty[14:15], c(density[[name]][2], NA), info = name)
  }
})

test_that("chondrite densities and heat capacities are those of v2.0.0", {
  for (name in paste0(chondrites, "_composition")) expect_identical(loaded_materials[[name]][14:15], v2_materials[[name]][14:15], info = name)
})

test_that("the elements of each material add up to 100 wt. %", {
  elements <- data_file[data_file$unit == "wt. %", ]
  totals <- tapply(elements$value, elements$material, sum, na.rm = TRUE)
  expect_length(totals, 18)
  expect_lt(max(abs(totals - 100)), 0.01)
})

test_that("every row has a source, and an uncertainty is blank or positive", {
  expect_named(data_file, c("material", "quantity", "value", "unit", "uncertainty", "source"))
  expect_identical(nrow(data_file), 314L)
  expect_true(all(nzchar(data_file$source)))
  expect_true(all(is.na(data_file$uncertainty) | data_file$uncertainty > 0))
})

test_that("AccretR.R finds its data file from any working directory", {
  folder <- copy_of_code(readLines(materials_file))
  relative <- file.path(basename(folder), "AccretR.R")
  expect_identical(source_from(tempdir(), file.path(folder, "AccretR.R")), loaded_materials)
  expect_identical(source_from(tempdir(), relative), loaded_materials)
  expect_identical(source_from(tempdir(), relative, chdir = TRUE), loaded_materials)
  expect_identical(source_from(folder, "AccretR.R"), loaded_materials)

  # The same when another script in a different folder sources it.
  outer <- tempfile(fileext = ".R")
  writeLines(sprintf("source(%s, local = TRUE)", deparse(file.path(folder, "AccretR.R"))), outer)
  expect_identical(source_from(dirname(script_file), outer), loaded_materials)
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
  damaged$repeated_nickel <- c(lines, grep("^CM,Ni,", lines, value = TRUE))
  damaged$unknown_quantity <- c(lines, "CM,Iron,1,wt. %,,not confirmed")
  for (case in names(damaged)) {
    folder <- copy_of_code(damaged[[case]])
    expect_error(source_from(folder, "AccretR.R"), "must give CM exactly one value", info = case)
  }
  # Nickel may be blank or left out.
  nickel <- grep("^CM,Ni,", lines)
  for (changed in list(lines[-nickel], replace(lines, nickel, "CM,Ni,,wt. %,,no value"))) {
    CM <- source_from(copy_of_code(changed), "AccretR.R")$CM_composition
    expect_identical(CM, replace(CM_composition, 16, NA))
  }
  # The order of the rows does not matter.
  expect_identical(source_from(copy_of_code(c(lines[1], rev(lines[-1]))), "AccretR.R"), loaded_materials)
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
  expect_identical(excel$source[excel$material == "Comet_67P_ice_rich" & excel$quantity == "density"], "P\u00e4tzold et al. (2019), Table 1, before perihelion")

  folder <- copy_of_code()
  file.copy(excel_file, file.path(folder, "AccretR_materials.csv"))
  expect_identical(source_from(folder, "AccretR.R"), loaded_materials)
})
