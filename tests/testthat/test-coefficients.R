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

test_that("from_ergm() maps the fit's own names, checked against its terms", {
  skip_if_not_installed("ergm")
  nw <- as_network(test_network())
  selected <- c(2, 3)
  fit <- suppressMessages(ergm::ergm(
    nw ~ edges + nodefactor("race", levels = selected)
  ))
  fitted <- stats::coef(fit)
  selected <- rev(selected)
  converted <- from_ergm(fit)
  expect_identical(converted$coef[names(fitted)], c(fitted))
  expect_identical(converted$coef[["nodefactor.race.B"]], 0)
  reversed <- fit
  reversed$coefficients <- rev(fit$coefficients)
  expect_identical(from_ergm(reversed), converted)
  selected <- c(1, 2)
  expect_error(
    from_ergm(fit), "not the statistics of its terms evaluated now",
    class = "ergmkit_error"
  )
  selected <- c(2, 3)
  renamed <- fit
  names(renamed$coefficients)[2] <- "nodefactor.race.Z"
  expect_error(
    from_ergm(renamed), "`nodefactor.race.Z` matches no statistic",
    class = "ergmkit_error"
  )
})

test_that("a coefficient without a name is an error", {
  spec <- ergm_spec(~edges, list())
  unnamed <- stats::setNames(2, NA_character_)
  expect_error(
    spec_coefs(spec, unnamed), "coefficient 1 has no name",
    class = "ergmkit_error"
  )
  expect_error(
    spec_coef_index(spec, unnamed), "coefficient 1 has no name",
    class = "ergmkit_error"
  )
})

test_that("nodemix pairs map in either orientation", {
  skip_if_not_installed("ergm")
  nw <- as_network(test_network())
  fit <- suppressMessages(ergm::ergm(
    nw ~ edges + nodemix("race", levels = c("W", "H", "B"))
  ))
  fitted <- stats::coef(fit)
  expect_true("mix.race.W.H" %in% names(fitted))
  converted <- from_ergm(fit)
  expect_identical(converted$coef[["mix.race.W.W"]], 0)
  expect_identical(
    converted$coef[["mix.race.H.W"]], fitted[["mix.race.W.H"]]
  )
  expect_identical(
    sum(converted$coef != 0), sum(fitted != 0)
  )
  expect_identical(spec_coefs(converted$spec, rev(fitted)), converted$coef)
})

test_that("a numeric level selection made under another scipen holds", {
  skip_if_not_installed("ergm")
  nw <- network::set.vertex.attribute(
    as_network(test_network()), "big", rep(c(1e5, 2e5), 30)
  )
  fit <- fit_under(100, nw ~ edges + nodematch("big", levels = "200000"))
  converted <- from_ergm(fit)
  expect_identical(
    converted$spec$definition$terms[[2]]$levels, list("2e+05")
  )
  node_attributes <- list(big = rep(c(1e5, 2e5), 30))
  edgelist <- network::as.edgelist(nw)
  edge_keys <- paste(edgelist[, 1], edgelist[, 2])
  is_non_edge <- function(dyad) !paste(dyad[1], dyad[2]) %in% edge_keys
  non_edges <- Filter(is_non_edge, combn(60, 2, simplify = FALSE))
  same_level <- function(level) {
    Find(function(dyad) all(node_attributes$big[dyad] == level), non_edges)
  }
  change <- change_stats(
    converted$spec, node_attributes, NULL, 60,
    rbind(same_level(2e5), same_level(1e5))
  )
  expect_identical(unname(change[, "nodematch.big"]), c(1, 0))
  expect_identical(
    unname(converted$coef), unname(stats::coef(fit))
  )
})

test_that("from_ergm() refuses a spec that counts other statistics", {
  skip_if_not_installed("ergm")
  nw <- network::set.vertex.attribute(
    as_network(test_network()), "g", rep(c(2, 1e5, 2e5), 20)
  )
  fit <- fit_under(0, nw ~ edges + nodematch("g", levels = c("2", "200000")))
  expect_error(
    from_ergm(fit), "nodematch.g 5 in the fit, 12 here",
    class = "ergmkit_error"
  )
  selected <- 1
  fit <- suppressMessages(ergm::ergm(
    nw ~ edges + nodematch("race", levels = selected)
  ))
  expect_identical(unname(from_ergm(fit)$coef), unname(stats::coef(fit)))
  selected <- 2
  expect_error(
    from_ergm(fit), "nodematch.race 6 in the fit, 14 here",
    class = "ergmkit_error"
  )
})

test_that("numeric levels map by their exact values, not their labels", {
  skip_if_not_installed("ergm")
  nw <- network::set.vertex.attribute(
    as_network(test_network()), "g", rep(c(2^62, 2^63), 30)
  )
  fit <- fit_under(999, nw ~ edges + nodefactor("g"))
  expect_identical(
    names(stats::coef(fit))[2], "nodefactor.g.9223372036854775808"
  )
  converted <- local({
    old <- options(scipen = -9)
    on.exit(options(old))
    from_ergm(fit)
  })
  expected <- unname(c(stats::coef(fit)[1], 0, stats::coef(fit)[2]))
  expect_identical(unname(converted$coef), expected)
  expect_identical(
    unname(spec_coefs(converted$spec, stats::coef(fit))), expected
  )
})

test_that("terms that fail to evaluate again are an ergmkit_error", {
  skip_if_not_installed("ergm")
  nw <- as_network(test_network())
  selected <- c(2, 3)
  fit <- suppressMessages(ergm::ergm(
    nw ~ edges + nodefactor("race", levels = selected)
  ))
  selected <- c(-1, 1)
  expect_error(
    from_ergm(fit), "only 0's may be mixed with negative subscripts",
    class = "ergmkit_error"
  )
})

## Eight nodes in two groups, with one tie inside each group and two across
two_groups <- function(attribute, values) {
  nw <- network::network.initialize(8, directed = FALSE)
  nw <- network::set.vertex.attribute(nw, attribute, values)
  network::add.edges(nw, c(1, 2, 4, 3, 5), c(2, 5, 7, 8, 6))
}

test_that("a selection of numbers in two notations is refused", {
  skip_if_not_installed("ergm")
  values <- rep(c(1e5, 2e5), each = 4)
  nw <- two_groups("g", values)
  dyads <- rbind(c(1, 2), c(5, 6))
  selected_changes <- function(fit) {
    spec <- from_ergm(fit)$spec
    unname(change_stats(spec, list(g = values), NULL, 8, dyads)[, 2])
  }
  mixed <- fit_under(
    0, nw ~ edges + nodematch("g", levels = c("1e+05", "200000"))
  )
  expect_error(
    from_ergm(mixed), "1e\\+05, 200000 are written in different notations",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(
      ~ nodematch("g", levels = c("1e+05", "200000")), list(g = values)
    ),
    "different notations",
    class = "ergmkit_error"
  )
  both <- fit_under(
    0, nw ~ edges + nodematch("g", levels = c("1e+05", "2e+05"))
  )
  expect_identical(selected_changes(both), c(1, 1))
  first <- fit_under(100, nw ~ edges + nodematch("g", levels = "100000"))
  expect_identical(selected_changes(first), c(1, 0))
})

test_that("an override cannot move a selection by position", {
  skip_if_not_installed("ergm")
  values <- rep(c("B", "C"), each = 4)
  fit <- suppressMessages(ergm::ergm(
    two_groups("g", values) ~ edges + nodematch("g", levels = 2)
  ))
  converted <- from_ergm(fit)
  change <- change_stats(
    converted$spec, list(g = values), NULL, 8, rbind(c(1, 2), c(5, 6))
  )
  expect_identical(unname(change[, "nodematch.g"]), c(0, 1))
  expect_identical(from_ergm(fit, list(g = values)), converted)
  expect_error(
    from_ergm(fit, list(g = c("B", "B", "B", "A", "C", "C", "C", "C"))),
    "a level selection picks other levels on `node_attributes`",
    class = "ergmkit_error"
  )
})

test_that("a changed selection is seen only by its names and counts", {
  skip_if_not_installed("ergm")
  values <- rep(c("A", "B"), each = 4)
  dyads <- rbind(c(1, 2), c(5, 6))
  selected_changes <- function(fit) {
    spec <- from_ergm(fit)$spec
    unname(change_stats(spec, list(g = values), NULL, 8, dyads)[, 2])
  }
  # one edge inside each group: A and B have the same count
  same_counts <- two_groups("g", values)
  selected <- 1
  pooled <- suppressMessages(ergm::ergm(
    same_counts ~ edges + nodematch("g", levels = selected)
  ))
  expect_identical(selected_changes(pooled), c(1, 0))
  # the fit keeps no selected level: the same name and count go unseen
  selected <- 2
  expect_identical(selected_changes(pooled), c(0, 1))
  selected <- 1
  other_counts <- network::add.edges(two_groups("g", values), 7, 8)
  pooled <- suppressMessages(ergm::ergm(
    other_counts ~ edges + nodematch("g", levels = selected)
  ))
  per_level <- suppressMessages(ergm::ergm(
    same_counts ~ edges + nodematch("g", diff = TRUE, levels = selected)
  ))
  selected <- 2
  expect_error(
    from_ergm(pooled), "counts other statistics on the fit's network",
    class = "ergmkit_error"
  )
  expect_error(
    from_ergm(per_level), "not the statistics of its terms evaluated now",
    class = "ergmkit_error"
  )
})

test_that("a centered covariate's fit converts", {
  skip_if_not_installed("ergm")
  z <- test_network()
  nw <- as_network(z)
  age <- z$node_attributes$age
  nw <- network::set.vertex.attribute(
    nw, "x", age - mean(age[z$edgelist]) + 1e-9
  )
  fit <- suppressMessages(ergm::ergm(nw ~ edges + nodecov("x")))
  expect_identical(unname(from_ergm(fit)$coef), unname(stats::coef(fit)))
})

test_that("a spec without terms parses without a warning", {
  spec <- local({
    old <- options(warn = 2)
    on.exit(options(old))
    parse_spec('{"ergmkit":1,"attributes":[],"terms":[]}')
  })
  expect_identical(spec$names, character())
  expect_identical(spec_coef_index(spec, numeric()), integer())
})
