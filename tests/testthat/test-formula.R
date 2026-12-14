## Formulas and fits: what a spec represents, and the errors for the rest

blocks_attributes <- list(g = rep(c("A", "B"), each = 4))

blocks_network <- function(edges) {
  nw <- network::network.initialize(8, directed = FALSE)
  nw <- network::set.vertex.attribute(nw, "g", blocks_attributes$g)
  network::add.edges(nw, edges[, 1], edges[, 2])
}

test_that("from_ergm() refuses directed and bipartite fits", {
  skip_if_not_installed("ergm")
  directed <- network::network.initialize(6, directed = TRUE)
  network::add.edges(directed, 1:3, 2:4)
  fit <- suppressMessages(ergm::ergm(directed ~ edges))
  expect_error(from_ergm(fit), "directed", class = "ergmkit_error")
  expect_error(
    from_ergm(fit, list()), "directed",
    class = "ergmkit_error"
  )
  bipartite <- network::network.initialize(6, directed = FALSE, bipartite = 2)
  network::add.edges(bipartite, c(1, 2, 1), c(3, 4, 5))
  fit <- suppressMessages(ergm::ergm(bipartite ~ edges))
  expect_error(from_ergm(fit), "bipartite", class = "ergmkit_error")
  expect_error(
    from_ergm(fit, list()), "bipartite",
    class = "ergmkit_error"
  )
  undirected <- network::network.initialize(6, directed = FALSE)
  network::add.edges(undirected, 1:3, 2:4)
  fit <- suppressMessages(ergm::ergm(undirected ~ edges))
  converted <- from_ergm(fit)
  expect_identical(converted$spec$names, "edges")
  expect_equal(unname(converted$coef), unname(stats::coef(fit)))
})

test_that("blocks() matches its arguments in ergm's order", {
  blocks_of <- function(constraints) {
    ergm_spec(~edges, blocks_attributes, constraints)$definition$blocks
  }
  a_a <- list(list(attr = "g", pairs = list(list("A", "A"))))
  expect_identical(blocks_of(~ blocks("g", levels2 = 1)), a_a)
  expect_identical(blocks_of(~ blocks("g", NULL, NULL, NULL, 1)), a_a)
  expect_identical(blocks_of(~ blocks(attr = "g", NULL, NULL, NULL, 1)), a_a)
  b_b <- list(list(attr = "g", pairs = list(list("B", "B"))))
  expect_identical(blocks_of(~ blocks("g", levels = "B", levels2 = 1)), b_b)
  expect_identical(blocks_of(~ blocks("g", NULL, NULL, "B", 1)), b_b)
  expect_identical(blocks_of(~ blocks("g", NULL, NULL, 2, TRUE)), b_b)
  expect_null(blocks_of(~ blocks("g", NULL, NULL, NULL, FALSE)))
  expect_error(
    blocks_of(~ blocks("g", "A")), "bipartite levels",
    class = "ergmkit_error"
  )
  expect_error(
    blocks_of(~ blocks("g", b2levels = 1)), "bipartite levels",
    class = "ergmkit_error"
  )
})

test_that("from_ergm() keeps a positional blocks() of a real fit", {
  skip_if_not_installed("ergm")
  nw <- blocks_network(cbind(c(2, 4, 5), c(5, 7, 8)))
  positional <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", NULL, NULL, NULL, 1)
  ))
  named <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", levels2 = 1)
  ))
  expect_identical(
    from_ergm(positional)$spec$definition$blocks,
    list(list(attr = "g", pairs = list(list("A", "A"))))
  )
  expect_identical(from_ergm(positional)$spec$json, from_ergm(named)$spec$json)
})

test_that("from_ergm() refuses an edge in a blocked dyad", {
  skip_if_not_installed("ergm")
  nw <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", levels2 = 1)
  ))
  expect_error(
    from_ergm(fit), "blocks\\(\\) on `g`.*levels A and A.*edge \\(1, 2\\)",
    class = "ergmkit_error"
  )
  expect_error(
    from_ergm(fit, blocks_attributes), "edge \\(1, 2\\)",
    class = "ergmkit_error"
  )
})

test_that("from_ergm() keeps blocks of absent dyads as structural zeros", {
  skip_if_not_installed("ergm")
  nw <- blocks_network(cbind(c(2, 4, 5), c(5, 7, 8)))
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", levels2 = 1)
  ))
  converted <- from_ergm(fit)
  expect_identical(
    converted$spec$definition$blocks,
    list(list(attr = "g", pairs = list(list("A", "A"))))
  )
  for (seed in 1:5) {
    drawn <- simulate_exact(
      8, converted$spec, 3, blocks_attributes, "thinning",
      seed = seed
    )
    expect_false(any(drawn[, 1] <= 4 & drawn[, 2] <= 4))
    expect_gt(nrow(drawn), 0)
  }
})

test_that("offset() takes exactly one term", {
  with_offsets <- ~ offset(edges) + offset(nodefactor("g"))
  expect_identical(
    ergm_spec(with_offsets, blocks_attributes)$json,
    ergm_spec(~ edges + nodefactor("g"), blocks_attributes)$json
  )
  for (formula in list(
    ~ offset(edges, foo = TRUE), ~ offset(edges, 1), ~ offset(),
    ~ offset(term = edges)
  )) {
    expect_error(
      ergm_spec(formula, list()), "offset\\(\\) takes one term",
      class = "ergmkit_error", label = deparse1(formula)
    )
  }
})

test_that("parser and argument errors are ergmkit_errors", {
  expect_error(
    parse_spec("{"), "model spec: invalid JSON",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ nodefactor(), list()),
    "nodefactor\\(\\) \\(missing argument: attr\\)",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ degrange(), list()), "missing argument: from",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~edges, list(g = 1:2), ~ blocks("g", typo = 1)),
    "unsupported constraint: .*unused argument",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ nodefactor(not_defined_anywhere), list()),
    "not_defined_anywhere.*not found",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~edges, list(g = 1:2), ~ blocks("g", levels2 = not_defined)),
    "not_defined.*not found",
    class = "ergmkit_error"
  )
})
