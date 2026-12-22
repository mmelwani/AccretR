# A socket cluster holds one connection per worker, so open connections count the workers left running.
open_workers <- function() nrow(showConnections())

# Count calls to stopCluster() while `code` runs. Open connections alone can miss a leak, because R closes forgotten ones whenever it next collects garbage.
count_cluster_stops <- function(code) {
  stops <- 0
  assign("stopCluster", function(cl) {
    stops <<- stops + 1
    parallel::stopCluster(cl)
  }, envir = globalenv())
  on.exit(rm("stopCluster", envir = globalenv()))
  force(code)
  stops
}

test_that("workers stop and the session is restored after an error in a body", {
  set.seed(1)
  before <- list(.Random.seed, RNGkind(), open_workers(), foreach::getDoParRegistered(), foreach::getDoParName())
  stops <- count_cluster_stops(
    expect_error(run_accretr(body = "Enceladus", particle_radius_fn = function(r) stop("impact failed"), cores = 2, seed = 1), "impact failed")
  )
  expect_identical(stops, 1)
  expect_identical(list(.Random.seed, RNGkind(), open_workers(), foreach::getDoParRegistered(), foreach::getDoParName()), before)
})

test_that("workers stop and output returns to the console when the output file cannot be written", {
  workers <- open_workers()
  sinks <- sink.number()
  expect_error(suppressWarnings(quick_run(cores = 2, out_file = file.path(tempdir(), "no such folder", "out.txt"))))
  expect_identical(open_workers(), workers)
  expect_identical(sink.number(), sinks)
})

test_that("a successful run writes its file and leaves the random number generator alone", {
  out_file <- tempfile()
  sinks <- sink.number()
  old_kind <- RNGkind("Wichmann-Hill", "Box-Muller")
  on.exit(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
  set.seed(1)
  before <- .Random.seed
  quick_run(cores = 2, seed = 9, out_file = out_file)
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind()[1:2], c("Wichmann-Hill", "Box-Muller"))
  expect_identical(sink.number(), sinks)
  expect_true(any(grepl("Mean maximum H2O", readLines(out_file))))
})

test_that("a session that has drawn no random numbers stays that way", {
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv()))
  if (!is.null(old_seed)) rm(".Random.seed", envir = globalenv())
  quick_run(cores = 1, seed = 9)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("the user's own parallel backend still works after a run", {
  cluster <- parallel::makeCluster(2)
  on.exit({
    parallel::stopCluster(cluster)
    foreach::registerDoSEQ()
  })
  doParallel::registerDoParallel(cluster)
  quick_run(cores = 1, seed = 1)
  `%dopar%` <- foreach::`%dopar%`
  expect_identical(foreach::getDoParWorkers(), 2L)
  expect_identical(foreach::foreach(i = 1:3, .combine = c) %dopar% i^2, c(1, 4, 9))
})

test_that("everything foreach has registered is unchanged by a run", {
  registry <- get(".foreachGlobals", envir = asNamespace("foreach"))
  original <- as.list(registry, all.names = TRUE)
  on.exit({
    rm(list = ls(registry, all.names = TRUE), envir = registry)
    list2env(original, envir = registry)
  })

  rm(list = ls(registry, all.names = TRUE), envir = registry)
  quick_run(cores = 1, seed = 1)
  expect_length(ls(registry, all.names = TRUE), 0)

  # Registers a backend for %do% as well as %dopar%.
  foreach::registerDoSEQ()
  before <- as.list(registry, all.names = TRUE, sorted = TRUE)
  expect_true(foreach::getDoSeqRegistered())
  quick_run(cores = 1, seed = 1)
  expect_true(foreach::getDoSeqRegistered())
  expect_identical(as.list(registry, all.names = TRUE, sorted = TRUE), before)
})
