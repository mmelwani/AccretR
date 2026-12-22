# Run every test: Rscript tests/testthat.R, from the repository folder.
library(testthat)
test_dir("tests/testthat", reporter = "check", stop_on_failure = TRUE)
