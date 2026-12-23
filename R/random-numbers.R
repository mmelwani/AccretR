# One independent L'Ecuyer-CMRG random number stream per body, derived from `seed`. Because a stream belongs to a body and not to a worker, results do not depend on how many workers there are or which worker builds which body. Leaves the session's random number generator on L'Ecuyer-CMRG, so call it only where AccretR_session_restorer() will undo that.
AccretR_body_streams <- function(seed, n){
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  streams <- vector("list", n)
  stream <- .Random.seed
  for (i in seq_len(n)) {
    streams[[i]] <- stream
    stream <- parallel::nextRNGStream(stream)
  }
  streams
}

# Record the state of the session's random number generator, and return a function that puts it back.
AccretR_session_restorer <- function(){
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  function(){
    suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3])) # R warns whenever the pre-3.6 "Rounding" sampler is selected
    if (is.null(old_seed)) {
      rm(list = intersect(".Random.seed", ls(globalenv(), all.names = TRUE)), envir = globalenv())
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
  }
}
