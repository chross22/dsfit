report <- function(...) {
  paste(utils::capture.output(suppressWarnings(diagnose_sweep(...))),
        collapse = "\n")
}

survey <- function(n = 300, blind = 0, sd = 800, ...) {
  set.seed(4)
  d <- abs(stats::rnorm(n, 0, sd)) + blind
  data.frame(object = seq_len(n), distance = d, ...)
}

test_that("it reports rather than fits", {
  out <- report(survey(), model_set(c("hn", "hr")), truncation = 3000)

  expect_match(out, "dsfit sweep diagnosis")
  expect_match(out, "Nothing was fitted")
  expect_match(out, "2 candidates: hn, hr")
})

test_that("the return value is what was reached, for picking up from", {
  res <- suppressWarnings(
    diagnose_sweep(survey(), model_set("hn"), truncation = 3000)
  )
  expect_named(res, c("structure", "prepared", "models"))
  expect_s3_class(res$structure, "dsfit_structure")
  expect_true(is.data.frame(res$models))
})

test_that("truncation is required, as it is for a sweep", {
  expect_error(diagnose_sweep(survey()), "`truncation` is required")
})

test_that("a guard failure stops the run and says which guard", {
  both <- survey(50)
  both$distbegin <- 0
  both$distend <- 100

  out <- report(both, truncation = 400)
  expect_match(out, "FAIL")
  expect_match(out, "different likelihoods")
  expect_match(out, "Stopped")

  # And it hands back what it reached, so the structure is still inspectable.
  utils::capture.output(
    res <- suppressWarnings(diagnose_sweep(both, truncation = 400))
  )
  expect_s3_class(res$structure, "dsfit_structure")
  expect_null(res$prepared)
})

test_that("attrition is broken down by reason", {
  d <- survey(200)
  d$distance[1:20] <- NA
  out <- report(d, model_set("hn"), truncation = 500, left = 50)

  expect_match(out, "20 with no distance")
  expect_match(out, "beyond the truncation")
  expect_match(out, "inside `left`")
})

test_that("a truncation that throws away most of the survey is flagged", {
  # Legal, and rarely intended - usually a units mismatch.
  out <- report(survey(300, sd = 2000), model_set("hn"), truncation = 300)
  expect_match(out, "WARN")
  expect_match(out, "% of the detections")
  expect_match(out, "units")
})

test_that("too few detections to fit is a failure, not a warning", {
  out <- report(survey(30), model_set("hn"), truncation = 5000)
  expect_match(out, "FAIL")
  expect_match(out, "shape rather than evidence")

  # And the middle band is a warning.
  mid <- report(survey(50), model_set("hn"), truncation = 5000)
  expect_match(mid, "WARN")
  expect_match(mid, "below the 60-80")
})

test_that("a covariate formula naming an absent column is caught", {
  # This otherwise fails inside mrds, with a message that does not name the
  # column that is missing.
  out <- report(survey(200), model_set("hn", formula = ~beaufort),
                truncation = 3000)
  expect_match(out, "FAIL")
  expect_match(out, "not in `data`: beaufort")
})

test_that("a covariate that cannot inform detection is flagged", {
  constant <- survey(200, beaufort = 2)
  out <- report(constant, model_set("hn", formula = ~beaufort),
                truncation = 3000)
  expect_match(out, "single value")

  gappy <- survey(200)
  gappy$beaufort <- c(rep(NA, 10), rep(1:4, length.out = 190))
  out2 <- report(gappy, model_set("hn", formula = ~beaufort),
                 truncation = 3000)
  expect_match(out2, "missing values")
})

test_that("an abrupt edge is not treated as handled just because gamma is there", {
  # The correction that matters. Gamma models a gradual reduction toward the
  # trackline; a geometric cutoff is a discontinuity, and no key function is
  # discontinuous. Calling it handled was false reassurance in exactly the case
  # the vignette uses to demonstrate every candidate failing its fit test.
  blind <- survey(300, blind = 100)

  with_gamma <- report(blind, model_set(c("hn", "gamma")), truncation = 3000)
  expect_match(with_gamma, "WARN")
  expect_match(with_gamma, "geometric edge")
  expect_match(with_gamma, "including gamma")
  expect_match(with_gamma, "fail its goodness-of-fit test")

  # Without gamma, the same edge, without the clause about gamma.
  without <- report(blind, model_set(c("hn", "hr")), truncation = 3000)
  expect_match(without, "geometric edge")
  expect_no_match(without, "including gamma")

  # Left truncation is the treatment that matches an edge, and removes it.
  with_left <- report(blind, model_set("hn"), truncation = 3000, left = 100)
  expect_match(with_left, "removed by left truncation")
  expect_no_match(with_left, "geometric edge")
})

test_that("onset shape separates an edge from a rise, without fitting", {
  set.seed(3)
  abrupt <- data.frame(distance = 100 + abs(stats::rnorm(1500, 0, 700)))
  expect_equal(onset_shape(abrupt, 100, 2500), "abrupt")

  x <- seq(100, 2500, length.out = 2000)
  gradual <- data.frame(
    distance = sample(x, 1500, replace = TRUE,
                      prob = stats::dnorm(x, mean = 900, sd = 500))
  )
  expect_equal(onset_shape(gradual, 100, 2500), "gradual")

  # Too few detections to judge the shape of anything.
  expect_equal(onset_shape(data.frame(distance = 1:10), 1, 100), "unknown")
})

test_that("a rise into the empty strip is what gamma is for", {
  set.seed(3)
  x <- seq(120, 3000, length.out = 3000)
  rising <- data.frame(
    object = 1:1500,
    distance = sample(x, 1500, replace = TRUE,
                      prob = stats::dnorm(x, mean = 1000, sd = 550))
  )
  out <- report(rising, model_set(c("hn", "gamma")), truncation = 3000)
  expect_match(out, "detections rise into the empty strip")
  expect_no_match(out, "geometric edge")
})

test_that("gamma and left together are still double counting", {
  out <- report(survey(300, blind = 100), model_set(c("hn", "gamma")),
                truncation = 3000, left = 100)
  expect_match(out, "blind spot twice")
})

test_that("absent structure is noted, ambiguous structure is warned about", {
  # A survey that had one observer team is not misconfigured, so saying so on
  # every dataset as a WARN would bury the cases that are. Half-present
  # double-observer structure is the opposite - it gets mistaken for the real
  # thing - so that one warns.
  plain <- report(survey(200), model_set("hn"), truncation = 3000)
  expect_match(plain, "note  estimate perception bias")
  expect_no_match(plain, "WARN  estimate perception bias")

  half <- survey(200)
  half$observer <- rep(1:2, 100)
  ambiguous <- report(half, model_set("hn"), truncation = 3000)
  expect_match(ambiguous, "WARN  estimate perception bias")
})

test_that("universal and merely-absent findings are not warned about", {
  # Availability is unsupported for every table and having no covariates is a
  # fact rather than a fault. Warning about either trains the reader to skim.
  out <- report(survey(200), model_set("hn"), truncation = 3000)
  expect_no_match(out, "estimate availability")
  expect_no_match(out, "WARN  fit covariate models")
})

test_that("an ordinary smallest distance is not mistaken for a blind spot", {
  # Every continuous distance has a minimum, so "nearest > 0" would fire on
  # every survey ever flown. Only an empty strip wide against the truncation
  # counts.
  ordinary <- report(survey(300), model_set(c("hn", "hr")), truncation = 3000)
  expect_no_match(ordinary, "no detections inside")
  expect_no_match(ordinary, "no key function reproduces")
})

test_that("the assumption no check can make for you is stated", {
  out <- report(survey(200), model_set("hn"), truncation = 3000)
  expect_match(out, "g\\(0\\) = 1")
  expect_match(out, "ranking looks untouched")
})

test_that("a clean survey reports no problems", {
  out <- report(survey(300, size = 2L), model_set(c("hn", "hr")),
                truncation = 3000, left = NULL)
  expect_match(out, "No problems found")
})

test_that("circling distances are a WARN line, not an escaped R warning", {
  d <- survey()
  d$distance_source <- c("circling", rep("angle", nrow(d) - 1))
  expect_no_warning(out <- paste(utils::capture.output(
    diagnose_sweep(d, model_set("hn"), truncation = 3000)
  ), collapse = "\n"))
  expect_match(out, "WARN  1 distance\\(s\\) have `distance_source == \"circling\"`")
  expect_match(out, "Problems above")
})

test_that("break-off distances stop the run at the guards", {
  d <- survey()
  d$distance_source <- c("break_off", rep("angle", nrow(d) - 1))
  out <- report(d, model_set("hn"), truncation = 3000)
  expect_match(out, "FAIL  1 distance\\(s\\) have `distance_source == \"break_off\"`")
  expect_match(out, "would not reach `mrds`")
})

test_that("empty samples are not counted as truncation loss", {
  # 300 detections, none beyond the truncation, plus 400 flatfile rows for
  # samples with no detection. Nothing was lost to truncation.
  d <- survey(300, sd = 100)
  d <- rbind(d, data.frame(object = 301:700, distance = NA))
  out <- report(d, model_set("hn"), truncation = 3000)
  expect_no_match(out, "truncation drops")
})

test_that("a non-model-set `models` stops the run with a reason", {
  out <- report(survey(), "hn", truncation = 3000)
  expect_match(out, "FAIL  could not build the model set")
})

test_that("zero rows is a failure, not an ok", {
  out <- report(survey()[0, ], model_set("hn"), truncation = 3000)
  expect_match(out, "FAIL  0 rows")
})

test_that("covariate checks use the rows that will be fitted", {
  # Empty samples carry NA covariates, but they are dropped before fitting.
  d <- survey(300, sd = 100, beaufort = rep(0:4, 60))
  d <- rbind(d, data.frame(object = 301:320, distance = NA, beaufort = NA))
  out <- report(d, model_set("hn", formula = ~beaufort), truncation = 3000)
  expect_no_match(out, "missing values")
})

test_that("too few detections to classify the onset is a note, not an ok", {
  # 30 detections with a 500 m empty strip, and gamma in the set.
  d <- survey(30, blind = 500, sd = 800)
  out <- report(d, model_set(c("hn", "gamma")), truncation = 3000)
  expect_match(out, "note  no detections inside")
  expect_no_match(out, "rise into the empty strip to")
})

test_that("data that cannot be read stops the run at the data step", {
  out <- paste(utils::capture.output(
    res <- diagnose_sweep(list(distance = 1:10), model_set("hn"),
                          truncation = 3000)
  ), collapse = "\n")
  expect_match(out, "FAIL  could not read the detections")
  expect_null(res$structure)
})

test_that("a gradual blind spot with neither left nor gamma is a warning", {
  # Detections rise into an empty strip (a gamma shape, shifted out 100 m):
  # not an abrupt edge, and nothing in the model set handles it.
  set.seed(4)
  d <- data.frame(object = 1:300,
                  distance = 100 + stats::rgamma(300, shape = 4, scale = 200))
  out <- report(d, model_set("hn"), truncation = 3000)
  expect_match(out, "WARN  no detections inside 210.1")
  expect_match(out, "neither `left` nor the gamma key is in use")
})

test_that("two columns naming one variable are warned about", {
  skip_if_not_installed("narwcr")
  d <- survey(300, BEAUFORT = rep(0:4, 60))
  d$beaufort <- d$BEAUFORT
  out <- report(d, model_set("hn"), truncation = 3000)
  expect_match(out, "WARN  two columns name")
})

test_that("an unparseable formula string contributes no covariates", {
  expect_equal(formula_vars("~ ("), character(0))
  expect_equal(formula_vars("~a + b"), c("a", "b"))
})

test_that("missing covariate values are reported as fits mrds will refuse", {
  set.seed(3)
  d <- data.frame(object = 1:300, distance = abs(stats::rnorm(300, 0, 120)),
                  bf = sample(0:4, 300, TRUE))
  d$bf[1:60] <- NA
  out <- report(d, model_set("hn", formula = list(~1, ~bf)), truncation = 350)
  expect_match(out, "mrds refuses to fit")
  expect_no_match(out, "drops rows")
})

test_that("a left truncation short of the empty strip is not called a fix", {
  # Empty to about 105; left = 5 leaves nearly all of it inside the fit.
  set.seed(4)
  d <- data.frame(object = 1:300, distance = 100 + abs(stats::rnorm(300, 0, 800)))
  out <- report(d, model_set("hn"), truncation = 3000, left = 5)
  expect_match(out, "is still inside the fit")
  expect_no_match(out, "removed by left truncation")
  out <- report(d, model_set("hn"), truncation = 3000, left = 100)
  expect_match(out, "removed by left truncation at 100")
})

test_that("left = 0 does not trigger the gamma double-count warning", {
  out <- report(survey(), model_set(c("hn", "gamma")), truncation = 3000,
                left = 0)
  expect_no_match(out, "blind spot twice")
})

test_that("the empty strip must be wider than chance to count as a blind spot", {
  # Under a flat density near the line, a first gap of 3.49 mean spacings is
  # exceeded 5% of the time (k = 10).
  even <- data.frame(distance = seq(10, 200, by = 10))
  expect_false(empty_strip_unusual(even, 10))
  far <- data.frame(distance = c(100, seq(101, 110, by = 1), 120))
  expect_true(empty_strip_unusual(far, 100))
  # Too few exact distances, or binned data: left to the 2% rule alone.
  expect_true(empty_strip_unusual(data.frame(distance = c(50, 60)), 50))
  expect_true(empty_strip_unusual(binned_data(), 0))
})

test_that("mixed exact and binned distances fail at the data step", {
  both <- data.frame(object = 1:4, distance = c(10, NA, 30, NA),
                     distbegin = c(NA, 0, NA, 100), distend = c(NA, 50, NA, 200))
  out <- report(both, truncation = 400)
  expect_match(out, "FAIL  4 rows, exact and binned distances mixed")
})
