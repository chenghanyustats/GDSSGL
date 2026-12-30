options(GDSSGL.allow_sampling=FALSE)
suppressPackageStartupMessages(library(GDSSGL))
source(system.file("test-support","fixture_suite.R",package="GDSSGL"))
run_fixture_suite("fixtures/reference.rds",tempfile("gdssgl_saved_test_"))
