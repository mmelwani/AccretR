# AccretR is a script, not a package, and it copies the global environment to its workers, so load it there.
source(test_path("..", "..", "AccretR.R"), local = globalenv())
source(test_path("reference", "cases.R"), local = globalenv())

# Run AccretR() in a temporary folder, because it always writes its figures to the working directory.
run_accretr <- function(..., out_file = NA) {
  old_dir <- setwd(tempdir())
  on.exit(setwd(old_dir))
  # grid.grab() warns about overwritten grobs on every run.
  withCallingHandlers(
    AccretR(..., out_file = out_file),
    warning = function(w) if (grepl("grobs overwritten", conditionMessage(w))) invokeRestart("muffleWarning")
  )
}

run_case <- function(case, ...) numeric_results(do.call(run_accretr, c(case, list(...))))

# A run that takes well under a second to accrete.
quick_run <- function(...) run_accretr(body = "Enceladus", particle_radius_fn = runaway_growth, bootstrap_n = 4, ...)
