# Run at the repository root with this version installed.
options(GDSSGL.allow_sampling = FALSE)
Sys.unsetenv("GDSSGL_RUN_AUTHORIZED_FIT")
suppressPackageStartupMessages(library(knitr))
rmd <- "vignettes/getting-started.Rmd"
version <- unname(read.dcf("DESCRIPTION", fields = "Version")[1L, 1L])
stopifnot(identical(as.character(packageVersion("GDSSGL")), version))
r <- tempfile(fileext = ".R")
purl(rmd, output = r, documentation = 2, quiet = TRUE)
x <- parse(file = r, keep.source = FALSE)
stopifnot(length(x) == 62L, identical(x, parse(file = "inst/doc/getting-started.R", keep.source = FALSE)))
stopifnot(file.copy(r, "inst/doc/getting-started.R", overwrite = TRUE),
          file.copy(rmd, "inst/doc/getting-started.Rmd", overwrite = TRUE))
cat("PASS 62 approved tutorial expressions\n")
Sys.setenv(GDSSGL_TUTORIAL_OUTPUT = file.path(tempdir(), "gd_outputs"))
knit(rmd, output = "inst/doc/getting-started.md", quiet = TRUE, envir = new.env())
stopifnot(isFALSE(getOption("GDSSGL.allow_sampling")))
stopifnot(system2("pandoc", c("-s", "-f", "markdown", "-t", "html5",
  "--template=tools/tutorial.html", "--metadata", paste0("version=", version),
  "--wrap=none", "--no-highlight", "inst/doc/getting-started.md",
  "-o", "inst/doc/getting-started.html")) == 0)
cat("PASS saved example, Markdown and standalone HTML\n")
