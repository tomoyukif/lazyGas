# File locks for companion writes and one-time GDS preparation.

.lazygas_lock_state <- new.env(parent = emptyenv())
.lazygas_lock_state$depth <- 0L

.lock_owner_alive <- function(lock_dir) {
  pid_path <- file.path(lock_dir, "pid")
  if (!file.exists(pid_path)) {
    return(TRUE)
  }
  pid <- suppressWarnings(as.integer(readLines(pid_path, warn = FALSE)[[1L]]))
  if (!is.finite(pid) || pid <= 0L) {
    return(TRUE)
  }
  if (identical(pid, Sys.getpid())) {
    return(TRUE)
  }
  file.exists(file.path("/proc", as.character(pid)))
}

.with_dir_lock <- function(lock_dir, expr, timeout = 600) {
  lock_dir <- as.character(lock_dir)[[1L]]
  deadline <- Sys.time() + timeout
  repeat {
    if (dir.create(lock_dir, showWarnings = FALSE)) {
      writeLines(as.character(Sys.getpid()), file.path(lock_dir, "pid"))
      break
    }
    if (!.lock_owner_alive(lock_dir)) {
      unlink(lock_dir, recursive = TRUE, force = TRUE)
      next
    }
    if (Sys.time() > deadline) {
      stop("Timed out waiting for lock: ", lock_dir, call. = FALSE)
    }
    Sys.sleep(0.05)
  }
  on.exit(unlink(lock_dir, recursive = TRUE, force = TRUE), add = TRUE)
  force(expr)
}

.store_lock_dir <- function(object) {
  file.path(.store_path(object), ".write.lock")
}

.with_store_lock <- function(object, expr) {
  if (.store_is_gds(object) || is.null(.store_path(object))) {
    return(force(expr))
  }
  if (.lazygas_lock_state$depth > 0L) {
    return(force(expr))
  }
  .lazygas_lock_state$depth <- .lazygas_lock_state$depth + 1L
  on.exit({
    .lazygas_lock_state$depth <- .lazygas_lock_state$depth - 1L
  }, add = TRUE)
  .with_dir_lock(.store_lock_dir(object), expr)
}
