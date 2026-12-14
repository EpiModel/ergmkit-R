## Coefficients of real fits mapped onto specs: by the fit's terms, by name
## whatever the order and the spelling of numbers, and the errors

## A fit's coefficients under `scipen`
fit_under <- function(scipen, formula, ...) {
  old <- options(scipen = scipen)
  on.exit(options(old))
  suppressMessages(ergm::ergm(formula, ...))
}

test_that("from_ergm() maps a real fit, with offsets and dropped levels", {
  skip_if_not_installed("ergm")
  nw <- network::set.vertex.attribute(
    as_network(test_network()), "big", rep(c(1e5, 2e5), 30)
  )
  fit <- fit_under(0,
    nw ~ edges + nodefactor("race") + absdiff("age", pow = 1e-4) +
      absdiff("age", pow = 0.5) + offset(nodematch("grp", diff = TRUE)),
    offset.coef = c(-1, -2, -3, -4)
  )
  converted <- from_ergm(fit)
  expect_identical(converted$spec$names, c(
    "edges", "nodefactor.race.B", "nodefactor.race.H", "nodefactor.race.W",
    "absdiff1e-04.age", "absdiff0.5.age", paste0("nodematch.grp.", 1:4)
  ))
  fitted <- stats::coef(fit)
  expect_identical(converted$coef[["nodefactor.race.B"]], 0)
  expect_identical(
    unname(converted$coef[names(converted$coef) != "nodefactor.race.B"]),
    unname(fitted)
  )
  expect_identical(
    unname(converted$coef[paste0("nodematch.grp.", 1:4)]), c(-1, -2, -3, -4)
  )
  expect_identical(spec_coefs(converted$spec, rev(fitted)), converted$coef)
})

test_that("a fit made under another scipen maps the same", {
  skip_if_not_installed("ergm")
  nw <- network::set.vertex.attribute(
    as_network(test_network()), "big", rep(c(1e5, 2e5), 30)
  )
  formula <- nw ~ edges + nodefactor("big") + absdiff("age", pow = 1e-4)
  by_position <- function(fit) {
    fitted <- unname(stats::coef(fit))
    c(fitted[1], 0, fitted[2:3])
  }
  fixed <- fit_under(100, formula)
  expect_identical(
    names(stats::coef(fixed)),
    c("edges", "nodefactor.big.200000", "absdiff0.0001.age")
  )
  converted <- from_ergm(fixed)
  expect_identical(converted$spec$names, c(
    "edges", "nodefactor.big.1e+05", "nodefactor.big.2e+05",
    "absdiff1e-04.age"
  ))
  expect_identical(unname(converted$coef), by_position(fixed))
  expect_identical(
    spec_coefs(converted$spec, stats::coef(fixed)), converted$coef
  )
  scientific <- fit_under(0, formula)
  in_fixed_session <- local({
    old <- options(scipen = 100)
    on.exit(options(old))
    from_ergm(scientific)
  })
  expect_identical(
    in_fixed_session$spec$names[2:4],
    c("nodefactor.big.100000", "nodefactor.big.200000", "absdiff0.0001.age")
  )
  expect_identical(unname(in_fixed_session$coef), by_position(scientific))
})

test_that("names match whatever their order and the spelling of numbers", {
  node_attributes <- list(
    big = c(1e5, 2e5), age = c(20, 30), g = c("a", "b")
  )
  spec <- ergm_spec(
    ~ edges + nodefactor("big") + absdiff("age", pow = 1e-4) +
      absdiff("age", pow = 1e5) + degrange(from = 1e5),
    node_attributes
  )
  expect_identical(spec$names, c(
    "edges", "nodefactor.big.1e+05", "nodefactor.big.2e+05",
    "absdiff1e-04.age", "absdiff1e+05.age", "deg100000+"
  ))
  expected <- stats::setNames(c(-3, 0, 0.5, 0.1, 0.2, 0.3), spec$names)
  spellings <- list(
    c("nodefactor.big.200000", "absdiff0.0001.age", "absdiff100000.age"),
    c("nodefactor.big.2e+05", "absdiff1e-04.age", "absdiff1e+05.age")
  )
  for (spelled in spellings) {
    coef <- stats::setNames(c(0.3, 0.1, 0.5, 0.2, -3), c(
      "deg1e+05+", spelled[2], spelled[1], spelled[3], "offset(edges)"
    ))
    expect_identical(spec_coefs(spec, coef), expected)
    expect_identical(spec_coef_index(spec, coef), c(6L, 4L, 3L, 5L, 1L))
  }
})

test_that("unknown, duplicate and ambiguous names are errors", {
  spec <- ergm_spec(~ edges + nodefactor("g"), list(g = c("100000", "1e+05")))
  expect_error(
    spec_coefs(spec, c(nodefactor.g.Z = 1)),
    "coefficient `nodefactor.g.Z` matches no statistic",
    class = "ergmkit_error"
  )
  expect_error(
    spec_coefs(spec, c(edges = 1, `offset(edges)` = 2)),
    "statistic `edges` has two coefficients: edges, offset\\(edges\\)",
    class = "ergmkit_error"
  )
  expect_error(
    spec_coefs(spec, c(nodefactor.g.100000 = 1)),
    "matches several statistics: nodefactor.g.100000, nodefactor.g.1e\\+05",
    class = "ergmkit_error"
  )
  expect_error(
    spec_coefs(spec, c(1, 2)), "2 unnamed coefficients for 3 statistics",
    class = "ergmkit_error"
  )
  expect_identical(unname(spec_coefs(spec, c(1, 2, 3))), c(1, 2, 3))
})

test_that("netest() estimates map through the generic interface", {
  skip_if_not_installed("ergm")
  skip_if_not_installed("EpiModel")
  netest <- getExportedValue("EpiModel", "netest")
  dissolution_coefs <- getExportedValue("EpiModel", "dissolution_coefs")
  nw <- network::set.vertex.attribute(
    as_network(test_network()), "big", rep(c(1e5, 2e5), 30)
  )
  formation <- ~ edges + nodefactor("big") + nodematch("race", diff = TRUE) +
    absdiff("age", pow = 2)
  observed <- simulate(
    stats::update(formation, nw ~ .),
    coef = c(-3, 0.2, 0.3, 0, 0, -0.001), seed = 2
  )
  targets <- summary(stats::update(formation, observed ~ .))
  estimate <- local({
    old <- options(scipen = 100)
    on.exit(options(old))
    suppressMessages(netest(observed,
      formation = formation, target.stats = unname(targets),
      coef.diss = dissolution_coefs(~ offset(edges), 10), verbose = FALSE
    ))
  })
  expect_true("nodefactor.big.200000" %in% names(estimate$coef.form))
  spec <- ergm_spec(estimate$formation, observed, estimate$constraints)
  coef <- spec_coefs(spec, estimate$coef.form)
  netest_coef <- estimate$coef.form
  expect_identical(coef[["edges"]], netest_coef[["edges"]])
  expect_identical(coef[["nodefactor.big.1e+05"]], 0)
  expect_identical(
    coef[["nodefactor.big.2e+05"]], netest_coef[["nodefactor.big.200000"]]
  )
  race_names <- paste0("nodematch.race.", c("B", "H", "W"))
  expect_identical(unname(coef[race_names]), unname(netest_coef[race_names]))
  expect_identical(coef[["absdiff2.age"]], netest_coef[["absdiff2.age"]])
  expect_identical(
    spec_coefs(spec, rev(estimate$coef.form)), coef
  )
})
