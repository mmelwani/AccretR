source(test_path("reference", "cases.R"), local = TRUE)

# Run AccretR() in a temporary folder, because it always writes its figures to the working directory.
run_accretr <- function(..., out_file = NA) {
  old_dir <- setwd(tempdir())
  on.exit(setwd(old_dir))
  AccretR(..., out_file = out_file)
}

run_case <- function(case, ...) numeric_results(do.call(run_accretr, c(case, list(...))))

# A run that takes well under a second to accrete.
quick_run <- function(...) run_accretr(body = "Enceladus", particle_radius_fn = runaway_growth, bootstrap_n = 4, ...)
