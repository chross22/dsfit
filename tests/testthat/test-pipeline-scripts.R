# The numbered scripts in inst/scripts/ are the documented way to run an
# analysis (docs/03-running-a-pipeline.md). This runs all five, in order, in a
# temporary directory, and checks each writes what its header says it writes.

skip_if_not_installed("mrds")
skip_on_cran()

test_that("the five pipeline scripts run in order and write their outputs", {
  scripts <- system.file("scripts", package = "dsfit")
  files <- sort(list.files(scripts, pattern = "^0[1-5].*\\.R$",
                           full.names = TRUE))
  expect_length(files, 5)

  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  withr::local_seed(1)
  for (f in files) {
    suppressMessages(suppressWarnings(
      utils::capture.output(source(f, local = new.env()))
    ))
  }

  out <- file.path(dir, "dsfit-output")
  expect_setequal(list.files(out), c(
    "01-detections.rds", "02-settings.rds", "03-sweep.rds",
    "03-selection-table.csv", "04-chosen-model.rds",
    "04-detection-function.png", "05-g0.rds"
  ))

  # Each saved object is the kind the next step expects.
  settings <- readRDS(file.path(out, "02-settings.rds"))
  expect_named(settings, c("truncation", "left", "covariates"))
  expect_true(is.numeric(settings$truncation) && settings$truncation > 0)

  sw <- readRDS(file.path(out, "03-sweep.rds"))
  expect_s3_class(sw, "dsfit_sweep")
  expect_equal(nrow(sw$table), 16)  # 2 keys x 2^3 covariate formulas
  expect_true(all(sw$table$converged))

  fit <- readRDS(file.path(out, "04-chosen-model.rds"))
  expect_s3_class(fit, "ddf")
  expect_equal(fit$criterion, min(sw$table$aic))

  expect_s3_class(readRDS(file.path(out, "05-g0.rds")), "dsfit_g0")
})

test_that("the g(0) script takes availability on the trackline", {
  # g(0) is detection on the trackline, so the window is the one at distance
  # 0 (51.22 s), not further out where an aircraft's window is longer.
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  scripts <- system.file("scripts", package = "dsfit")
  for (f in file.path(scripts, c("01-load-data.R", "02-check-data.R",
                                  "05-g0-correction.R"))) {
    suppressMessages(suppressWarnings(
      utils::capture.output(source(f, local = new.env()))
    ))
  }
  g <- readRDS(file.path(dir, "dsfit-output", "05-g0.rds"))
  avail <- g$components[g$components$component == "availability", ]
  e <- example_dive_intervals
  expect_equal(avail$value, availability(e$surface, e$dive, 51.22)$value)
})

test_that("the fitting script runs with the uniform key and adjustments", {
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  scripts <- system.file("scripts", package = "dsfit")
  fit03 <- readLines(file.path(scripts, "03-fit-detection-functions.R"))
  fit03 <- sub('^keys <- c\\("hn", "hr"\\)$', 'keys <- "unif"', fit03)
  fit03 <- sub("^adjustment <- NULL$", 'adjustment <- "cos"', fit03)
  fit03 <- sub("^order <- NULL$", "order <- 2", fit03)
  writeLines(fit03, "03-unif.R")
  withr::local_seed(1)
  for (f in c(file.path(scripts, c("01-load-data.R", "02-check-data.R")),
              "03-unif.R")) {
    suppressMessages(suppressWarnings(
      utils::capture.output(source(f, local = new.env()))
    ))
  }
  sw <- readRDS(file.path(dir, "dsfit-output", "03-sweep.rds"))
  expect_equal(sw$table$model_id, "unif+cos(1,2)")
})
