verdict <- function(x, check) {
  x$table$supported[x$table$check == check]
}
detail <- function(x, check) {
  x$table$detail[x$table$check == check]
}

exact <- function(n = 200, ...) {
  set.seed(1)
  data.frame(object = seq_len(n), distance = abs(stats::rnorm(n, 0, 120)), ...)
}

test_that("exact distances admit Cramer-von Mises, binned do not", {
  e <- detection_structure(exact())
  expect_true(verdict(e, "test fit with Cramer-von Mises"))

  b <- detection_structure(binned_data())
  expect_false(verdict(b, "test fit with Cramer-von Mises"))
  expect_match(detail(b, "test fit with Cramer-von Mises"), "empirical")

  # Chi-square goes the other way: available for both, but weaker for exact
  # because mrds picks the cutpoints.
  expect_true(verdict(b, "test fit with chi-square"))
  expect_match(detail(b, "test fit with chi-square"), "survey's own bins")
  expect_match(detail(e, "test fit with chi-square"), "weaker")
})

test_that("a single-observer table cannot estimate perception, and says why", {
  s <- detection_structure(exact())
  expect_false(verdict(s, "estimate perception bias"))
  expect_match(detail(s, "estimate perception bias"), "no `observer`")
  # The reason matters more than the verdict: this is not fixable with more data.
  expect_match(detail(s, "estimate perception bias"), "at any sample size")
})

test_that("real double-observer structure is recognised", {
  io <- data.frame(
    object = rep(1:50, each = 2),
    distance = rep(abs(stats::rnorm(50, 0, 120)), each = 2),
    observer = rep(1:2, 50),
    detected = rep(1L, 100)
  )
  expect_true(verdict(detection_structure(io), "estimate perception bias"))
})

test_that("partial double-observer structure is neither yes nor no", {
  # `observer` without `detected` is the shape that most invites being treated
  # as double-observer data when it is not.
  half <- exact(50)
  half$observer <- rep(1:2, 25)
  s <- detection_structure(half)
  expect_true(is.na(verdict(s, "estimate perception bias")))
  expect_match(detail(s, "estimate perception bias"), "`detected` is missing")

  # And the reverse.
  other <- exact(50)
  other$detected <- 1L
  expect_true(is.na(verdict(detection_structure(other),
                            "estimate perception bias")))
})

test_that("one observer is not two", {
  one <- exact(50)
  one$observer <- 1L
  one$detected <- 1L
  s <- detection_structure(one)
  expect_false(verdict(s, "estimate perception bias"))
  expect_match(detail(s, "estimate perception bias"), "two independent teams")
})

test_that("observers who never share a sighting are flagged", {
  # Both columns present and two observers, but no object seen twice - so
  # nothing to mark and recapture.
  d <- exact(50)
  d$observer <- rep(1:2, 25)
  d$detected <- 1L
  s <- detection_structure(d)
  expect_true(is.na(verdict(s, "estimate perception bias")))
  expect_match(detail(s, "estimate perception bias"), "no `object` appears twice")
})

test_that("availability is never supported, for any table", {
  # Not a defect in a dataset: it cannot be estimated from distances at all.
  for (d in list(exact(), binned_data(), exact(20))) {
    s <- detection_structure(d)
    expect_false(verdict(s, "estimate availability"))
    expect_match(detail(s, "estimate availability"), "availability\\(\\)")
  }
})

test_that("sample size is reported against the usual guideline", {
  expect_match(detail(detection_structure(exact(200)),
                      "fit a detection function"), "at or above")
  expect_match(detail(detection_structure(exact(50)),
                      "fit a detection function"), "below the 60-80")
  expect_match(detail(detection_structure(exact(20)),
                      "fit a detection function"), "below the 40")
})

test_that("covariate candidates exclude the structural columns", {
  d <- exact(100)
  d$beaufort <- sample(0:4, 100, replace = TRUE)
  d$size <- 1L
  d$Region.Label <- "a"
  s <- detection_structure(d)

  expect_true(verdict(s, "fit covariate models"))
  expect_equal(s$summary$covariates, "beaufort")
  # `size`, `object` and the flatfile columns are structure, not covariates.
  expect_false(any(c("size", "object", "Region.Label") %in% s$summary$covariates))
})

test_that("a constant column is not a covariate candidate", {
  d <- exact(100)
  d$always_three <- 3
  expect_false(verdict(detection_structure(d), "fit covariate models"))
})

test_that("mixed and missing distances are reported, not fitted", {
  both <- exact(50)
  both$distbegin <- 0
  both$distend <- 100
  s <- detection_structure(both)
  expect_true(is.na(verdict(s, "fit a detection function")))
  expect_match(detail(s, "fit a detection function"), "different")

  none <- data.frame(object = 1:10, beaufort = 1:10)
  n <- detection_structure(none)
  expect_false(verdict(n, "fit a detection function"))
  expect_equal(n$summary$type, "none")
})

test_that("group size is reported because abundance needs it", {
  expect_false(verdict(detection_structure(exact()),
                       "carry group size to abundance"))
  with_size <- exact(50)
  with_size$size <- 2L
  expect_true(verdict(detection_structure(with_size),
                      "carry group size to abundance"))
})

test_that("it reports rather than enforces", {
  # prepare_distance_data() errors on data this only describes, which is the
  # division of labour: one is a gate, the other is a briefing.
  both <- exact(50)
  both$distbegin <- 0
  both$distend <- 100

  expect_s3_class(detection_structure(both), "dsfit_structure")
  expect_error(prepare_distance_data(both, truncation = 400))
})

test_that("printing groups by verdict and keeps the caveat", {
  d <- exact(200)
  d$beaufort <- sample(0:4, 200, replace = TRUE)
  out <- paste(utils::capture.output(print(detection_structure(d))),
               collapse = "\n")

  expect_match(out, "dsfit_structure")
  expect_match(out, "can:")
  expect_match(out, "cannot:")
  expect_match(out, "nearest detection")
  expect_match(out, "not a reason to do it")
})

test_that("bad input is refused", {
  expect_error(detection_structure("not a table"), "data frame")
})

test_that("NARWC identifier columns are not offered as detection covariates", {
  skip_if_not_installed("narwcr")

  # Before narwcr's vocabulary was consulted, this reported FILEID, EVENTNO,
  # LATITUDE and LONGITUDE as things to model detection on. A file identifier
  # and an event counter are not survey conditions.
  d <- exact(120)
  d$FILEID <- rep(c("A", "B"), 60)
  d$EVENTNO <- seq_len(120)
  d$LATITUDE <- seq(41, 43, length.out = 120)
  d$LONGITUDE <- seq(-71, -69, length.out = 120)
  d$SPECCODE <- rep(c("RIWH", "HUWH"), 60)
  d$BEAUFORT <- rep(0:4, 24)

  s <- detection_structure(d)
  expect_false(any(c("FILEID", "EVENTNO", "LATITUDE", "LONGITUDE") %in%
                     s$summary$covariates))
  expect_true("BEAUFORT" %in% s$summary$covariates)
})

test_that("a programme's spelling of a condition is still recognised", {
  skip_if_not_installed("narwcr")

  # narwcr's aliases carry SEASTATE, SEA_STATE and BFT onto BEAUFORT. Without
  # them each spelling would be an unrecognised column.
  d <- exact(120)
  d$SEASTATE <- rep(0:4, 24)
  s <- detection_structure(d)

  expect_true("SEASTATE" %in% s$summary$covariates)
  expect_match(detail(s, "fit covariate models"), "survey conditions: SEASTATE")
})

test_that("columns narwcr does not know are still offered", {
  # An unrecognised column may well be a real covariate, so the vocabulary
  # narrows the false positives without narrowing the true ones.
  d <- exact(120)
  d$boatname <- rep(c("x", "y"), 60)
  expect_true("boatname" %in% detection_structure(d)$summary$covariates)
})

test_that("classification works without narwcr installed", {
  # The fallback is the mrds and flatfile names alone, which is right for
  # non-NARWC data and merely less informed for NARWC data.
  local_mocked_bindings(has_narwcr = function() FALSE)
  vocab <- narwc_vocabulary()
  expect_equal(vocab, list(structural = character(0),
                           conditions = character(0), aliases = list()))

  d <- exact(120)
  d$beaufort <- rep(0:4, 24)
  d$size <- 1L
  s <- detection_structure(d)
  expect_true("beaufort" %in% s$summary$covariates)
  expect_false("size" %in% s$summary$covariates)
})

test_that("the narwcr vocabulary is actually reaching us when installed", {
  skip_if_not_installed("narwcr")

  # Without this, narwcr dropping or renaming any of the three functions the
  # vocabulary is built from degrades silently: classification falls back to
  # dsfit's own column list and the NARWC-shaped false positives quietly
  # return. A red test is the point.
  vocab <- narwc_vocabulary()

  expect_gt(length(vocab$structural), 0)
  expect_gt(length(vocab$conditions), 0)
  expect_gt(length(vocab$aliases), 0)

  # The specific facts the classification relies on.
  expect_true("FILEID" %in% vocab$structural)
  expect_true("BEAUFORT" %in% vocab$conditions)
  expect_equal(vocab$aliases[["SEASTATE"]], "BEAUFORT")
  expect_equal(vocab$aliases[["LEGTYPE_BK"]], "LEGTYPE")
})

test_that("two columns naming one variable are reported, not silently doubled", {
  skip_if_not_installed("narwcr")

  # A MEMDR-era file can carry both LEGTYPE and LEGTYPE_BK, meaning the same
  # thing. narwcr resolves it on read; unresolved, the pair is ambiguous, and
  # nothing here can tell which one a fit should use.
  d <- exact(120)
  d$LEGTYPE <- rep(1:2, 60)
  d$LEGTYPE_BK <- rep(1:2, 60)

  s <- detection_structure(d)
  expect_named(s$summary$duplicates, "LEGTYPE")
  expect_setequal(s$summary$duplicates$LEGTYPE, c("LEGTYPE", "LEGTYPE_BK"))

  out <- paste(utils::capture.output(print(s)), collapse = "\n")
  expect_match(out, "two columns name LEGTYPE")
  expect_match(out, "prefer_source")
})

test_that("a column displaced on read is not offered as a covariate", {
  skip_if_not_installed("narwcr")

  # read_narwc(prefer_source = TRUE) keeps the loser as <TARGET>_ORIGINAL
  # rather than discarding it. Those are superseded duplicates kept for
  # traceability, and offering one as a covariate would undo the decision.
  d <- exact(120)
  d$LEGTYPE <- rep(1:2, 60)
  d$LEGTYPE_ORIGINAL <- rep(3:4, 60)

  s <- detection_structure(d)
  expect_false("LEGTYPE_ORIGINAL" %in% s$summary$covariates)
  # And it is not counted as a second LEGTYPE either.
  expect_length(s$summary$duplicates, 0)
})

test_that("an unrelated column ending in _ORIGINAL is left alone", {
  # The rule keys on the stem being a variable narwcr knows, so a user's own
  # column is not swept up by a suffix match.
  d <- exact(120)
  d$notes_ORIGINAL <- rep(c("a", "b"), 60)
  expect_true("notes_ORIGINAL" %in% detection_structure(d)$summary$covariates)
})

test_that("distance_source is provenance, not a covariate", {
  # It varies in exactly the case that matters - a flatfile mixing angle,
  # exact and circling distances - and that is when it must not be offered.
  set.seed(1)
  d <- data.frame(object = 1:100, distance = abs(stats::rnorm(100, 0, 120)),
                  distance_source = rep(c("angle", "exact"), 50))
  s <- detection_structure(d)
  expect_false("distance_source" %in% s$summary$covariates)
})

test_that("column vocabulary is matched without regard to case", {
  skip_if_not_installed("narwcr")
  set.seed(1)
  d <- data.frame(distance = abs(stats::rnorm(100, 0, 100)),
                  BEAUFORT = sample(0:4, 100, TRUE),
                  beaufort = sample(0:4, 100, TRUE),
                  latitude = stats::runif(100), LATITUDE = stats::runif(100))
  s <- detection_structure(d)
  expect_false(any(c("latitude", "LATITUDE") %in% s$summary$covariates))
  expect_equal(length(s$summary$duplicates), 2)
})

test_that("a column with no name is not a covariate, and does not fail", {
  d <- exact(120)
  d$beaufort <- rep(0:4, 24)
  names(d)[ncol(d)] <- ""
  expect_no_error(s <- detection_structure(d))
  expect_false("" %in% s$summary$covariates)
})

test_that("summaries describe no distances and mixed distances in words", {
  none <- utils::capture.output(print(detection_structure(exact(5)[0, ])))
  expect_true(any(grepl("0 rows, no distances", none)))
  both <- data.frame(distance = c(10, NA), distbegin = c(NA, 0),
                     distend = c(NA, 50))
  out <- utils::capture.output(print(detection_structure(both)))
  expect_true(any(grepl("exact and binned distances mixed", out)))
})

test_that("an observer column with one team says value, not values", {
  d <- exact(10)
  d$observer <- 1
  d$detected <- 1
  expect_match(detail(detection_structure(d), "estimate perception bias"),
               "takes only 1 value;")
})
