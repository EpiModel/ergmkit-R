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

test_that("a formula keeps its terms' order and the attributes' levels", {
  x <- test_network()
  spec <- ergm_spec(
    ~ edges + nodefactor("race") + offset(nodematch("grp", diff = TRUE)) +
      absdiff("age"),
    x$node_attributes
  )
  expect_s3_class(spec, "ergmkit_spec")
  expect_identical(spec$names, c(
    "edges", paste0("nodefactor.race.", 1:3),
    paste0("nodematch.grp.", 1:4), "absdiff.age"
  ))
  expect_identical(spec$levels$race, 1:3)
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
    edges = -4, nodefactor.race.2 = 0.2, nodefactor.race.3 = 0.3,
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
    spec_coefs(spec, c(nodefactor.race.9 = 1)), "matches no statistic",
    class = "ergmkit_error"
  )
  expect_error(spec_coefs(spec, 1:3), "unnamed", class = "ergmkit_error")
})

test_that("ergm fits map onto specs", {
  skip_if_not_installed("ergm")
  nw <- as_network(test_network())
  fit <- ergm::ergm(nw ~ edges + nodefactor("race") + nodematch("grp"))
  mapped <- from_ergm(fit)
  expect_identical(
    unname(mapped$coef[names(stats::coef(fit))]), unname(stats::coef(fit))
  )
  expect_identical(unname(mapped$coef["nodefactor.race.1"]), 0)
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
  refused(~ concurrent(by = "race"), "unsupported term: concurrent")
  refused(~ nodefactor("race", bogus = 1), "unsupported term")
  refused(~ nodefactor("sex"), "not among the nodes' attributes")
  refused(
    ~ nodefactor("age") + nodecov("age"), "both as categorical and as numeric"
  )
  refused(~edges, "unsupported constraint", ~ bd(maxout = 1))
})

## Attributes are numbers, as in the crate: integers, doubles, logicals as 0
## and 1; strings, factors and a spec whose levels are not numbers are refused.
test_that("attributes are numbers", {
  x <- test_network()
  not_numbers <- "attribute `race`: not numbers"
  as_strings <- list(race = c("B", "H", "W")[x$node_attributes$race])
  expect_error(
    ergm_spec(~ nodefactor("race"), as_strings), not_numbers,
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ nodefactor("race"), lapply(as_strings, factor)), not_numbers,
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ nodecov("race"), as_strings), not_numbers,
    class = "ergmkit_error"
  )
  logical_spec <- ergm_spec(
    ~ nodefactor("hiv", levels = TRUE), list(hiv = c(TRUE, FALSE, TRUE))
  )
  expect_identical(
    logical_spec$names, c("nodefactor.hiv.0", "nodefactor.hiv.1")
  )
  expect_identical(logical_spec$levels$hiv, 0:1)
  text_levels <- sub(
    '"levels":["1","2","3"]', '"levels":["B","H","W"]',
    ergm_spec(~ nodefactor("race"), x$node_attributes)$json,
    fixed = TRUE
  )
  expect_error(
    parse_spec(text_levels),
    'attribute `race`: levels "B", "H", "W" are not numbers',
    class = "ergmkit_error"
  )
  # labels that read as numbers must be R's text for them: "1.0" would be 1,
  # the same number as "1"
  other_text <- sub(
    '"levels":["B","H","W"]', '"levels":["1","1.0","03"]', text_levels,
    fixed = TRUE
  )
  expect_error(
    parse_spec(other_text),
    'attribute `race`: levels "1.0", "03" are not numbers as R writes them',
    class = "ergmkit_error"
  )
  # integer levels that R writes shorter as doubles still read back
  large <- ergm_spec(~ nodefactor("g"), list(g = c(1L, 100000L)))
  expect_identical(parse_spec(spec_json(large))$names, large$names)
  expect_error(
    parse_spec(sub('"100000"', '"1e+05","100000"', large$json, fixed = TRUE)),
    'levels "1e+05", "100000" are the same number',
    fixed = TRUE, class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ nodecov("nope"), x$node_attributes),
    "attribute `nope` is not among the nodes' attributes",
    class = "ergmkit_error"
  )
})

test_that("blocks() become structural zeros, not statistics", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodefactor("race"), x$node_attributes,
    constraints = ~ blocks("race", levels2 = c(1, 3))
  )
  expect_length(spec$names, 4)
  expect_identical(
    spec$definition$blocks[[1]]$pairs, list(list("1", "1"), list("2", "2"))
  )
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
  # levels read back from their labels as numbers: the same draws
  coef <- c(-4, 0.5, -0.001)
  expect_identical(
    simulate_exact(x$n_nodes, back, coef, x$node_attributes, seed = 3),
    simulate_exact(x$n_nodes, spec, coef, x$node_attributes, seed = 3)
  )
  # a path is read, text is parsed: no guessing which one is given
  expect_error(suppressWarnings(read_spec(spec_json(spec))))
  expect_error(parse_spec(path))
})
