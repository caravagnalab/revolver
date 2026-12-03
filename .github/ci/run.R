phase <- commandArgs(trailingOnly = TRUE)[[1L]]
snapshot <- "https://packagemanager.posit.co/cran/2026-07-29"
lockfile <- ".github/ci/linux-lock.json"
check_args <- c("--no-manual", "--ignore-vignettes")
Sys.setenv(
  "_R_CHECK_CRAN_INCOMING_REMOTE_" = "false",
  NOT_CRAN = "true"
)

if (phase %in% c("lock", "restore")) {
  stopifnot(getRversion() == "4.5.0")
  options(repos = c(CRAN = snapshot))
  library_dir <- Sys.getenv("R_LIBS_USER")
  stopifnot(nzchar(library_dir))
  dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(library_dir, .libPaths()))
  if (!requireNamespace("pak", quietly = TRUE)) {
    install.packages("pak", lib = library_dir, type = "source")
  }
  if (phase == "lock") {
    pak::lockfile_create(
      c("deps::.", "any::pkgdown", "any::rcmdcheck"),
      lockfile = lockfile,
      dependencies = c("Depends", "Imports", "LinkingTo", "Suggests", "Config/Needs/website")
    )
  } else {
    pak::lockfile_install(lockfile, lib = library_dir)
  }
} else if (phase == "check") {
  rcmdcheck::rcmdcheck(args = check_args, build_args = c("--no-manual", "--no-build-vignettes"), error_on = "error", check_dir = "_ci-check")
} else if (phase == "site") {
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "."))
  if (status != 0L) quit(status = status)
  pkgdown::build_site(
    override = list(destination = "_site"),
    new_process = FALSE,
    install = FALSE,
    quiet = FALSE,
    preview = FALSE
  )
} else {
  stop("Unknown CI phase: ", phase)
}
