# Standalone saved-output checks. No fitting or dependency downloads.
options(GDSSGL.allow_sampling = FALSE)
if (nzchar(Sys.getenv("GDSSGL_RUN_AUTHORIZED_FIT"))) stop("Remove the fitting flag before starting")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2 || !nzchar(args[1L]))
  stop("Usage: Rscript --vanilla tools/run_saved.R NEW_DIRECTORY [LOCAL_SOURCE_TAR]")
this <- grep("^--file=", commandArgs(FALSE), value = TRUE)
stopifnot(length(this) == 1L)
repo <- dirname(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", this), fixed = TRUE), mustWork = TRUE)))
path <- function(...) file.path(repo, ...)
target <- args[1L]
if (file.exists(target)) stop("Refusing existing destination")
parent <- normalizePath(dirname(target), mustWork = TRUE)
if (parent == repo || startsWith(parent, paste0(repo, "/"))) stop("Choose a directory outside the source tree")
if (!all(vapply(c("Rcpp", "RcppArmadillo", "GIGrvg"), requireNamespace, logical(1), quietly = TRUE)))
  stop("Required packages must already be installed")
version <- unname(read.dcf(path("DESCRIPTION"), fields = "Version")[1, 1])
if (length(args) == 2L) {
  src <- normalizePath(args[2L], mustWork = TRUE)
  stopifnot(identical(basename(src), paste0("GDSSGL_", version, ".tar.gz")), !dir.exists(src))
  # Verify the distributed source archive before installation.
  expected <- "7417fb42d49b10d8c17833cdc9009c1e215b39368812f89b3345e0fd0767bdf7"
  if ("sha256sum" %in% getNamespaceExports("tools")) {
    hash <- unname(getExportedValue("tools", "sha256sum")(src))
  } else {
    exe <- Sys.which(c("sha256sum", "shasum"))
    if (!any(nzchar(exe))) stop("Use the source workflow or provide sha256sum or shasum")
    i <- which(nzchar(exe))[1L]
    ans <- system2(exe[i], c(if (i == 2L) c("-a", "256"), shQuote(src)), stdout = TRUE)
    if (length(ans) != 1L || !is.null(attr(ans, "status"))) stop("SHA-256 check failed")
    hash <- substr(ans, 1L, 64L)
  }
  if (!identical(as.character(hash), expected)) stop("Source archive SHA-256 mismatch")
  message("Verified source archive SHA-256")
} else {
  src <- file.path(tempdir(), "GDSSGL")
  src_items <- c("DESCRIPTION", "LICENSE", "NAMESPACE", "R", "inst", "man", "src", "tests", "vignettes")
  stopifnot(dir.create(src), all(file.copy(path(src_items), src, recursive = TRUE)))
}
stopifnot(dir.create(target))
work <- normalizePath(target, mustWork = TRUE)
lib <- file.path(work, "library")
stopifnot(dir.create(lib))
rbin <- function(x) file.path(R.home("bin"), if (.Platform$OS.type == "windows") paste0(x, ".exe") else x)
stopifnot(system2(rbin("R"), c("CMD", "INSTALL", "--preclean", "-l", shQuote(lib), shQuote(src))) == 0L)
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
suppressPackageStartupMessages(library(GDSSGL, lib.loc = lib))
stopifnot(identical(normalizePath(find.package("GDSSGL")), file.path(lib, "GDSSGL")),
          as.character(packageVersion("GDSSGL")) == version)
for (item in c("CITATION", "NOTICE", "licenses/GPL-3.0-only.txt", "licenses/CC-BY-4.0.txt", "doc/getting-started.R", "extdata/saved_example.rds", "test-support/fixture_suite.R")) {
  getraw <- function(f) readBin(f, "raw", n = file.size(f))
  stopifnot(identical(getraw(system.file(item, package = "GDSSGL", mustWork = TRUE)), getraw(path("inst", item))))
}
print(citation("GDSSGL"))
demo <- file.path(work, "demo")
tutorial <- file.path(work, "tutorial")
fixed <- file.path(work, "fixed")
stopifnot(system2(rbin("Rscript"), c("--vanilla", shQuote(path("tools", "run_demo.R")), shQuote(demo))) == 0L)
Sys.setenv(GDSSGL_TUTORIAL_OUTPUT = tutorial)
source(system.file("doc", "getting-started.R", package = "GDSSGL"), local = new.env(parent = globalenv()))
stopifnot(length(list.files(demo)) == 10L, length(list.files(tutorial)) == 6L)
for (m in c("GD", "WS")) for (suffix in c("_predictions.csv", "_allocation.csv")) {
  filename <- paste0(m, suffix)
  stopifnot(identical(read.csv(file.path(demo, filename)), read.csv(file.path(tutorial, filename))))
}
source(system.file("test-support", "fixture_suite.R", package = "GDSSGL"))
run_fixture_suite(path("tests", "fixtures", "reference.rds"), fixed)
ok <- read.csv(file.path(fixed, "EXPECTED_VS_OBSERVED.csv"))
bad <- read.csv(file.path(fixed, "NEGATIVE_CONTROLS.csv"))
stopifnot(isFALSE(getOption("GDSSGL.allow_sampling")), nrow(ok) == 31L, nrow(bad) == 34L,
          all(ok$status == "PASS"), all(bad$status == "REJECTED_AS_REQUIRED"))
cat("PASS 10 demo CSVs, 6 tutorial CSVs, 4 overlapping tables, 31 fixed comparisons, 34 expected rejections.\n")
