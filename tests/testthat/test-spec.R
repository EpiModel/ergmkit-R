## The formula and full-levels ergm formula of each term: the spec's names and
## change statistics must be ergm's for the full-levels formula
term_cases <- list(
  list(~edges, ~edges),
  list(~ nodematch("race"), ~ nodematch("race")),
  list(
    ~ nodematch("race", diff = TRUE),
    ~ nodematch("race", diff = TRUE, levels = TRUE)
  ),
  list(
    ~ nodematch("race", diff = TRUE, levels = "W"),
    ~ nodematch("race", diff = TRUE, levels = TRUE)
  ),
  list(
    ~ nodematch("race", levels = I(factor("W"))),
    ~ nodematch("race", levels = I(factor("W")))
  ),
  list(
    ~ nodematch("grp", levels = c(2, 4)),
    ~ nodematch("grp", levels = c(2, 4))
  ),
  list(
    ~ nodematch("grp", levels = I(c(3, 4))),
    ~ nodematch("grp", levels = I(c(3, 4)))
  ),
  list(~ nodefactor("race"), ~ nodefactor("race", levels = TRUE)),
  list(~ nodefactor("grp", levels = -2), ~ nodefactor("grp", levels = TRUE)),
  list(~ nodemix("race"), ~ nodemix("race", levels2 = TRUE)),
  list(~ nodecov("age"), ~ nodecov("age")),
  list(~ absdiff("age"), ~ absdiff("age")),
  list(~ absdiff("age", pow = 2), ~ absdiff("age", pow = 2)),
  list(~ absdiff("age", pow = 0.5), ~ absdiff("age", pow = 0.5)),
  list(~concurrent, ~concurrent),
  list(~ degrange(from = 3), ~ degrange(from = 3)),
  list(~isolates, ~isolates),
  list(
    ~ offset(nodematch(~race, diff = TRUE)),
    ~ nodematch("race", diff = TRUE, levels = TRUE)
  )
)

test_that("names and change statistics are ergm's", {
  skip_if_not_installed("ergm")
  x <- test_network()
  nw <- as_network(x)
  set.seed(2)
  dyads <- rbind(
    t(replicate(40, sort(sample(x$n_nodes, 2)))), x$edgelist[1:10, ]
  )
  key <- function(pairs) paste(pairs[, 1], pairs[, 2])
  for (case in term_cases) {
    spec <- ergm_spec(case[[1]], nw)
    before <- ergm_stats(case[[2]], x, x$edgelist)
    expect_identical(spec$names, names(before), label = deparse1(case[[1]]))
    expected <- t(vapply(seq_len(nrow(dyads)), function(k) {
      dyad <- dyads[k, , drop = FALSE]
      on <- key(x$edgelist) == key(dyad)
      if (any(on)) {
        before - ergm_stats(case[[2]], x, x$edgelist[!on, , drop = FALSE])
      } else {
        ergm_stats(case[[2]], x, rbind(x$edgelist, dyad)) - before
      }
    }, before))
    if (length(before) == 1) expected <- t(expected)
    got <- change_stats(spec, x$node_attributes, x$edgelist, x$n_nodes, dyads)
    expect_equal(unname(got), unname(expected), label = deparse1(case[[1]]))
  }
})

test_that("change statistics of no dyad are an empty matrix", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodefactor("race"), x$node_attributes)
  no_dyad <- matrix(integer(), ncol = 2)
  got <- change_stats(spec, x$node_attributes, x$edgelist, x$n_nodes, no_dyad)
  expect_identical(dim(got), c(0L, length(spec$names)))
  expect_identical(colnames(got), spec$names)
  # a population without a dyad
  alone <- change_stats(ergm_spec(~edges, list()), list(), NULL, 1, no_dyad)
  expect_identical(dim(alone), c(0L, 1L))
})

test_that("a formula keeps its terms' order and the attributes' levels", {
  x <- test_network()
  spec <- ergm_spec(
    ~ edges + nodefactor("race") + offset(nodematch("grp", diff = TRUE)) +
      absdiff("age"),
    x$node_attributes
  )
  expect_s3_class(spec, "ergmkit_spec")
  expect_identical(spec$names, c(
    "edges", paste0("nodefactor.race.", c("B", "H", "W")),
    paste0("nodematch.grp.", 1:4), "absdiff.age"
  ))
  expect_identical(spec$levels$race, c("B", "H", "W"))
  expect_identical(spec$levels$grp, 1:4)
  expect_output(print(spec), "4 terms, 9 statistics")
})

test_that("coefficients map by name, dropped levels at 0", {
  x <- test_network()
  spec <- ergm_spec(
    ~ edges + nodefactor("race") + nodematch("grp", diff = TRUE),
    x$node_attributes
  )
  coef <- c(
    edges = -4, nodefactor.race.H = 0.2, nodefactor.race.W = 0.3,
    `offset(nodematch.grp.2)` = -Inf
  )
  full <- spec_coefs(spec, coef)
  expect_identical(names(full), spec$names)
  expect_identical(unname(full), c(-4, 0, 0.2, 0.3, 0, -Inf, 0, 0))
  expect_identical(
    unname(spec_coefs(spec, seq_along(spec$names))),
    as.numeric(seq_along(spec$names))
  )
  expect_error(
    spec_coefs(spec, c(nodefactor.race.Q = 1)), "matches no statistic",
    class = "ergmkit_error"
  )
  expect_error(spec_coefs(spec, 1:3), "unnamed", class = "ergmkit_error")
  for (coef in list(factor(c(1, 2)), c(TRUE, FALSE), c("1", "2"), I(1:2))) {
    expect_error(
      spec_coefs(spec, coef), "`coef` must be numbers",
      class = "ergmkit_error", info = deparse(coef)
    )
  }
})

test_that("ergm fits map onto specs", {
  skip_if_not_installed("ergm")
  nw <- as_network(test_network())
  fit <- ergm::ergm(nw ~ edges + nodefactor("race") + nodematch("grp"))
  mapped <- from_ergm(fit)
  expect_identical(
    unname(mapped$coef[names(stats::coef(fit))]), unname(stats::coef(fit))
  )
  expect_identical(unname(mapped$coef["nodefactor.race.B"]), 0)
})

test_that("unsupported terms, arguments and constraints are refused, by name", {
  x <- test_network()
  refused <- function(formula, pattern, constraints = NULL) {
    expect_error(
      ergm_spec(formula, x$node_attributes, constraints), pattern,
      class = "ergmkit_error"
    )
  }
  refused(~ edges + gwesp(0.5, fixed = TRUE), "unsupported term: gwesp")
  refused(~ degrange(from = 1, to = 3), "unsupported term: degrange")
  refused(~ degrange(from = 1, to = -Inf), "to = Inf")
  refused(~ degrange(from = 1, to = c(Inf, Inf)), "to = Inf")
  for (from in list(2.5, "2", NA, -1, TRUE, Inf, 2^31, factor("2"))) {
    refused(
      eval(substitute(~ degrange(from = value), list(value = from))),
      "degrange\\(\\): `from` must be one whole number from 0 to 2147483647"
    )
  }
  expect_identical(
    ergm_spec(~ degrange(from = 2), x$node_attributes)$json,
    ergm_spec(~ degrange(from = 2L), x$node_attributes)$json
  )
  refused(~ concurrent(by = "race"), "unsupported term: concurrent")
  refused(~ nodefactor("race", bogus = 1), "unsupported term")
  refused(~ nodefactor("sex"), "not among the nodes' attributes")
  refused(
    ~ nodefactor("age") + nodecov("age"), "both as categorical and as numeric"
  )
  refused(~edges, "unsupported constraint", ~ bd(maxout = 1))
  refused(~ nodematch("race", levels = factor("W")), "levels as a factor")
  refused(~ nodematch("race", levels = NA), "levels with NA")
  refused(~ nodematch("race", levels = "Q"), "not a level: Q")
  refused(~ nodematch("race", diff = TRUE, levels = "Q"), "not a level: Q")
  refused(
    ~ nodematch("race", levels = rep(TRUE, 4)),
    "logical selection longer than the levels"
  )
  for (positions in list(2.5, 4, 0, c(1, -2))) {
    refused(
      eval(substitute(~ nodematch("race", levels = p), list(p = positions))),
      "levels: positions from 1 to 3, or their negatives"
    )
  }
  for (diff in list(1, "TRUE", NA, NULL, c(TRUE, FALSE))) {
    refused(
      eval(substitute(~ nodematch("race", diff = d), list(d = diff))),
      "diff: TRUE or FALSE"
    )
  }
  refused(
    ~ degrange(from = 2, homophily = 1), "homophily: TRUE or FALSE"
  )
  refused(~ absdiff("age", pow = NA), "pow: one finite number")
  refused(
    ~edges, "blocks\\(\\): levels \\(levels as a factor",
    ~ blocks("race", levels = factor("W"))
  )
})

test_that("blocks() become structural zeros, not statistics", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodefactor("race"), x$node_attributes,
    constraints = ~ blocks("race", levels2 = c(1, 3))
  )
  expect_length(spec$names, 4)
  expect_identical(
    spec$definition$blocks[[1]]$pairs, list(list("B", "B"), list("H", "H"))
  )
  reordered <- ergm_spec(~edges, x$node_attributes,
    constraints = ~ blocks("race", levels = c("W", "B"), levels2 = 1)
  )
  expect_identical(reordered$definition$blocks[[1]]$pairs, list(list("W", "W")))
})

test_that("specs survive JSON", {
  x <- test_network()
  spec <- ergm_spec(
    ~ edges + nodematch("grp", levels = c(2, 4)) + absdiff("age", pow = 2),
    x$node_attributes, ~ blocks(~race, levels2 = 2)
  )
  back <- parse_spec(spec_json(spec))
  expect_identical(back$names, spec$names)
  path <- tempfile(fileext = ".json")
  spec_json(spec, path)
  expect_identical(read_spec(path)$names, spec$names)
  # coded by labels: the same draws
  coef <- c(-4, 0.5, -0.001)
  expect_identical(
    simulate_exact(x$n_nodes, back, coef, x$node_attributes, seed = 3),
    simulate_exact(x$n_nodes, spec, coef, x$node_attributes, seed = 3)
  )
  # a path is read, text is parsed: no guessing which one is given
  expect_error(suppressWarnings(read_spec(spec_json(spec))))
  expect_error(parse_spec(path))
})

test_that("a spec's numbers and names survive saving", {
  one_dyad <- matrix(1:2, nrow = 1)
  pow <- 1 + .Machine$double.eps
  spec <- ergm_spec(~ absdiff("x", pow = pow), list(x = 1:2))
  path <- tempfile(fileext = ".json")
  spec_json(spec, path)
  expect_identical(spec$names, "absdiff1.x")
  for (back in list(parse_spec(spec_json(spec)), read_spec(path))) {
    expect_identical(back$definition, spec$definition)
    expect_identical(back$names, spec$names)
    expect_gt(change_stats(back, list(x = c(0, 2)), NULL, 2, one_dyad)[1], 2)
  }
  # 15 significant digits where they read back as the same double, else 17
  powers <- ergm_spec(
    ~ absdiff("x", pow = 1e-4) + absdiff("x", pow = 1 / 3), list(x = 1:2)
  )
  expect_identical(
    vapply(parse_spec(powers$json)$definition$terms, `[[`, 0, "pow"),
    c(1e-4, 1 / 3)
  )
  expect_match(powers$json, '"pow":0.0001}', fixed = TRUE)
  expect_match(powers$json, '"pow":0.33333333333333331}', fixed = TRUE)
})

test_that("a caller's string of class json is text in the JSON", {
  one_dyad <- matrix(1:2, nrow = 1)
  # the string `"x"`, quotes included, names another attribute than `x`
  key <- jsonlite::toJSON("x", auto_unbox = TRUE)
  node_attributes <- list('"x"' = 1:2, x = 3:4)
  spec <- ergm_spec(~ nodecov(key) + nodecov("x"), node_attributes)
  for (model_spec in list(spec, parse_spec(spec_json(spec)))) {
    expect_identical(model_spec$names, c('nodecov."x"', "nodecov.x"))
    expect_identical(
      vapply(jsonlite::parse_json(model_spec$json)$terms, `[[`, "", "attr"),
      c('"x"', "x")
    )
    expect_identical(
      unname(change_stats(model_spec, node_attributes, NULL, 2, one_dyad)),
      matrix(c(3, 7), nrow = 1)
    )
  }
  # a sampler's quoted text is no method
  quoted <- jsonlite::toJSON("types", auto_unbox = TRUE)
  edges_only <- ergm_spec(~edges, list())
  expect_error(
    compile_stergm(
      NULL, 6, edges_only, NULL, -1, NULL, list(),
      stergm_control(exact = quoted)
    ),
    'unknown variant `"types"`',
    fixed = TRUE, class = "ergmkit_error"
  )
  expect_error(
    simulate_exact(6, edges_only, -1, list(), method = quoted, seed = 1),
    'unknown variant `"types"`',
    fixed = TRUE, class = "ergmkit_error"
  )
})

test_that("parse_spec() parses text only, read_spec() reads a file", {
  spec <- ergm_spec(~edges, list())
  path <- tempfile(fileext = ".json")
  spec_json(spec, path)
  # the path of a spec's file is text, and not JSON
  expect_error(
    parse_spec(path), "model spec: invalid JSON",
    class = "ergmkit_error"
  )
  expect_identical(read_spec(path)$definition, spec$definition)
  text <- spec_json(spec)
  expect_identical(parse_spec(text)$definition, spec$definition)
  expect_identical(
    parse_spec(strsplit(text, "\n")[[1]])$definition, spec$definition
  )
  expect_error(
    parse_spec(c("{", '"ergmkit": 1,')), "model spec: invalid JSON",
    class = "ergmkit_error"
  )
})
