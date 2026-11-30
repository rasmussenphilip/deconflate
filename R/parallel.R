# Parallel runs ---------------------------------------------------------------
#
# The draws, and the differences of the nearest-inputs search, are runs of
# the model that do not depend on each other. With `cores` > 1, deconflate()
# starts that many R processes (a PSOCK cluster of the parallel package,
# which works on every platform) and shares the runs out among them. The
# inputs of every run are drawn in the main process, so the draws are the
# same, for the same seed, whatever the number of cores. The workers load the
# installed deconflate: it must be the version in use (after changing the
# package, install it before running in parallel).

# The number of cores to use: `cores` (a whole number, or "auto": all but
# one), by default getOption("deconflate.cores", 1); at most the number the
# computer has.
check_cores <- function(cores = NULL) {
  cores <- cores %||% getOption("deconflate.cores", 1L)
  avail <- tryCatch(parallel::detectCores(), error = function(e) NA_integer_)
  if (is.na(avail) || avail < 1L) avail <- 1L
  if (is.character(cores) && length(cores) == 1L && identical(cores, "auto")) return(max(1L, as.integer(avail) - 1L))
  if (!is.numeric(cores) || length(cores) != 1L || is.na(cores) || cores < 1 || cores != round(cores)) {
    dc_stop("input", "`cores` must be a whole number of 1 or more, or \"auto\" (all cores but one).")
  }
  cores <- as.integer(cores)
  if (cores > avail) {
    message(sprintf("This computer has %d cores: using %d.", avail, avail))
    cores <- as.integer(avail)
  }
  cores
}

parallel_min_runs <- 50L  # fewer runs than this: one core (starting the workers costs more)
parallel_chunk <- 4L      # draws handed out per worker at a time (progress lines in between)

# Start `cores` workers with deconflate loaded; NULL (one core) when
# `cores` is 1 or the workers cannot be started or cannot load this version.
start_cluster <- function(cores) {
  if (is.null(cores) || cores <= 1L) return(NULL)
  cl <- tryCatch(parallel::makePSOCKcluster(cores), error = function(e) NULL)
  if (is.null(cl)) {
    message("The parallel workers could not be started: running on one core.")
    return(NULL)
  }
  ok <- tryCatch(unlist(parallel::clusterEvalQ(cl, {
    requireNamespace("deconflate", quietly = TRUE) &&
      exists("worker_env", envir = asNamespace("deconflate"), inherits = FALSE)
  })), error = function(e) FALSE)
  if (!length(ok) || !all(ok)) {
    stop_cluster(cl)
    message("The parallel workers could not load this version of deconflate (install it first): running on one core.")
    return(NULL)
  }
  parallel::clusterEvalQ(cl, options(deconflate.progress = FALSE))
  cl
}

stop_cluster <- function(cl) {
  if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE)
  invisible(NULL)
}

# A worker's function for the runs (set once per task by cluster_set(), so
# that its data travel to each worker once).
worker_env <- new.env(parent = emptyenv())
dc_set_worker_fun <- function(f) {
  worker_env$fun <- f
  NULL
}
dc_worker_call <- function(x) worker_env$fun(x)

cluster_set <- function(cl, f) {
  if (!is.null(cl)) parallel::clusterCall(cl, dc_set_worker_fun, f)
  invisible(NULL)
}

# lapply(X, f) on the workers (f set by cluster_set()), load-balanced, in
# order; or here without a cluster.
cluster_map <- function(cl, X, f) {
  if (is.null(cl)) return(lapply(X, f))
  parallel::parLapplyLB(cl, X, dc_worker_call)
}
