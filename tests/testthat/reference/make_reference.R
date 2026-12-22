# Writes v2.0.0.csv by running the unmodified v2.0.0 code (commit f599d99). Run from the repository folder:
#   Rscript tests/testthat/reference/make_reference.R
#
# These numbers record what v2.0.0 did, right or wrong. Do not regenerate them from newer code to make a test pass.
#
# v2.0.0 has no `seed`, so the random streams are fed in from outside: with one worker, bodies are built in order, and
# every body starts by calling particle_radius_fn with the seed radius. The wrapper below uses that call to switch
# the worker to the body's own stream, which is the stream that `seed` gives the same body in newer code.

reference_dir <- normalizePath("tests/testthat/reference")
v2_file <- tempfile(fileext = ".R")
writeLines(system2("git", c("show", "f599d99:AccretR.R"), stdout = TRUE), v2_file)
source(v2_file)
source(file.path(reference_dir, "cases.R"))
setwd(tempdir()) # AccretR() writes its figures to the working directory

streams_from_seed <- function(seed, n) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  Reduce(function(stream, i) parallel::nextRNGStream(stream), seq_len(n - 1), .Random.seed, accumulate = TRUE)
}

run_v2 <- function(case) {
  streams <- streams_from_seed(case$seed, case$bootstrap_n)
  first_radius <- if (is.null(case$seed_radius_m)) formals(AccretR)$seed_radius_m else case$seed_radius_m
  draw_radius <- case$particle_radius_fn
  bodies_started <- 0
  case$particle_radius_fn <- function(r) {
    if (r == first_radius) {
      bodies_started <<- bodies_started + 1
      assign(".Random.seed", streams[[bodies_started]], envir = globalenv())
    }
    draw_radius(r)
  }
  case$seed <- NULL
  numeric_results(suppressWarnings(do.call(AccretR, c(case, list(cores = 1, out_file = NA)))))
}

results <- lapply(reference_cases(), run_v2)
rows <- lapply(names(results), function(case) {
  data.frame(case = case, quantity = names(results[[case]]), value = sprintf("%.17g", results[[case]]))
})
write.csv(do.call(rbind, rows), file.path(reference_dir, "v2.0.0.csv"), row.names = FALSE)
