# Both saved figures are pages of histograms in equal panels.

# Share of dark pixels in each panel, row by row. Bars, axes and text are dark, and the page is white.
dark_share <- function(file, rows, cols) {
  page <- png::readPNG(file)
  dark <- (page[, , 1] + page[, , 2] + page[, , 3])/3 < 0.5
  row_of <- ceiling(seq_len(nrow(dark))/nrow(dark)*rows)
  col_of <- ceiling(seq_len(ncol(dark))/ncol(dark)*cols)
  unlist(lapply(seq_len(rows), function(r) vapply(seq_len(cols), function(c) mean(dark[row_of == r, col_of == c]), numeric(1))))
}

test_that("every histogram appears in the saved figures", {
  # run_accretr() is not used, because this test needs its own folder.
  folder <- tempfile("figures")
  dir.create(folder)
  old_dir <- setwd(folder)
  on.exit(setwd(old_dir))
  expect_no_warning(AccretR(body = "Enceladus", particle_radius_fn = runaway_growth, bootstrap_n = 20, cores = 2, seed = 1, out_file = NA))
  expect_true(all(dark_share("AccretR_body_result_plot.png", 3, 2) > 0.01))
  expect_true(all(dark_share("AccretR_composition_result_plot.png", 6, 3) > 0.01)) # 13 elements, Ni, Cr, Mn, P and water
})

test_that("each saved histogram shows the quantity in its name", {
  # The mix needs materials with different elements, so that a swap of two quantities changes the mean.
  result <- quick_run(cores = 1, seed = 1)
  quantities <- c(setNames(paste(AccretR_main_elements, "wt. %"), paste0(AccretR_main_elements, "_wt_perc")),
                  Max_water_wt_perc = "maximum H2O wt. %", N_particles = "number of particles", Total_body_radius = "total body radius (m)",
                  Total_body_mass = "total body mass (kg)", Total_body_density = "body bulk density", Accretion_energy = "accretion energy (J)",
                  Temperature_LS1982 = "surface temperature, upper limit without radiation (K)")
  for (name in names(quantities)) {
    values <- get(paste0(name, "_all_runs_plot"), envir = globalenv())$data[[1]]
    expect_length(values, 4)
    expect_identical(mean(values), result[[paste("Mean", quantities[[name]])]], info = name)
  }
})

test_that("axis labels show the difference between ticks", {
  # With three digits, the first three radii would all read 1.56e+06.
  expect_identical(AccretR_axis_labels(c(NA, 1560800, 1560825, 1560850)), c(NA, "1560800", "1560825", "1560850"))
  expect_identical(AccretR_axis_labels(c(1560800, 1560802.5)), c("1560800.0", "1560802.5"))
  expect_identical(AccretR_axis_labels(c(250, 300, 350)), c("250", "300", "350"))
  expect_identical(AccretR_axis_labels(c(4.79919e22, 4.79922e22)), c("4.79919e+22", "4.79922e+22"))
  expect_identical(AccretR_axis_labels(1560802), "1560802") # one tick
})
