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

test_that("blocks() tells an omitted levels2 from NULL, every pair", {
  blocks_of <- function(constraints) {
    ergm_spec(~edges, blocks_attributes, constraints)$definition$blocks
  }
  a_a <- list(list(attr = "g", pairs = list(list("A", "A"))))
  expect_identical(blocks_of(~ blocks("g", levels = "A", levels2 = NULL)), a_a)
  expect_identical(blocks_of(~ blocks("g", NULL, NULL, "A", NULL)), a_a)
  expect_null(blocks_of(~ blocks("g", levels = "A")))
  for (constraints in list(
    ~ blocks("g", levels2 = "1"), ~ blocks("g", levels2 = I(1)),
    ~ blocks("g", levels2 = matrix(TRUE))
  )) {
    expect_error(
      blocks_of(constraints), "levels2: NULL, logicals or positions",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
})

test_that("from_ergm() keeps the pairs that blocks(levels2 = NULL) fixed", {
  skip_if_not_installed("ergm")
  present <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  absent <- blocks_network(cbind(c(2, 4, 5), c(5, 7, 8)))
  for (constraints in list(
    ~ blocks("g", levels = "A", levels2 = NULL),
    ~ blocks("g", NULL, NULL, "A", NULL)
  )) {
    fit <- suppressMessages(ergm::ergm(present ~ edges,
      constraints = constraints
    ))
    expect_error(from_ergm(fit), "edge \\(1, 2\\)", class = "ergmkit_error")
    fit <- suppressMessages(ergm::ergm(absent ~ edges,
      constraints = constraints
    ))
    expect_identical(
      from_ergm(fit)$spec$definition$blocks,
      list(list(attr = "g", pairs = list(list("A", "A"))))
    )
  }
  fit <- suppressMessages(ergm::ergm(present ~ edges,
    constraints = ~ blocks("g", levels2 = "1")
  ))
  expect_error(from_ergm(fit), "levels2", class = "ergmkit_error")
})

test_that("from_ergm() refuses blocks that select other pairs than the fit", {
  skip_if_not_installed("ergm")
  nw <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", levels2 = 3)
  ))
  expect_identical(
    from_ergm(fit)$spec$definition$blocks,
    list(list(attr = "g", pairs = list(list("B", "B"))))
  )
  extra_level <- list(g = rep(c("0", "A", "B"), length.out = 8))
  expect_error(
    from_ergm(fit, extra_level), "other level pairs on `node_attributes`",
    class = "ergmkit_error"
  )
  expect_identical(from_ergm(fit, blocks_attributes), from_ergm(fit))
  between <- blocks_network(cbind(c(2, 4), c(5, 7)))
  selected <- 1
  fit <- suppressMessages(ergm::ergm(between ~ edges,
    constraints = ~ blocks("g", levels2 = selected)
  ))
  selected <- c(1, 3)
  expect_error(
    from_ergm(fit), "the fit left 22 dyads free, .* leave 16",
    class = "ergmkit_error"
  )
})

test_that("a formula and its constraints have a formula's shape", {
  for (formula in list(list(quote(edges)), "edges", quote(edges), 1)) {
    expect_error(
      ergm_spec(formula, list()), "`formula` must be a formula",
      class = "ergmkit_error", label = deparse1(formula)
    )
  }
  edges_only <- ergm_spec(~edges, list())
  for (formula in list(nw ~ edges, quote(~edges))) {
    expect_identical(ergm_spec(formula, list()), edges_only)
  }
  for (constraints in list("~.", list(1), quote(.))) {
    expect_error(
      ergm_spec(~edges, list(), constraints),
      "`constraints` must be NULL or a formula",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
  for (constraints in list(NULL, ~., quote(~.))) {
    expect_identical(ergm_spec(~edges, list(), constraints), edges_only)
  }
})

test_that("a missing side or operand is refused before a term is evaluated", {
  evaluated <- function() stop("a term was evaluated")
  # quoted calls, and formulas R builds with a missing side
  for (formula in list(
    quote(`~`(edges, )), quote(`~`(, edges)), quote(`~`(, )),
    `~`(edges, ), `~`(, edges)
  )) {
    expect_error(
      ergm_spec(formula, list()), "`formula` must be .*no side missing",
      class = "ergmkit_error", label = deparse1(formula)
    )
  }
  for (formula in list(
    ~ `+`(edges, ), ~ `+`(, edges), ~ nodefactor(evaluated()) + `+`(edges, )
  )) {
    expect_error(
      ergm_spec(formula, list()), "a sum with a missing operand",
      class = "ergmkit_error", label = deparse1(formula)
    )
  }
  for (constraints in list(
    quote(`~`(., )), quote(`~`(, .)), `~`(., ), `~`(, .)
  )) {
    expect_error(
      ergm_spec(~edges, list(), constraints),
      "`constraints` must be NULL or a formula .*no side missing",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
  for (constraints in list(
    ~ `+`(., ), ~ blocks(evaluated()) + `+`(., ), "TNT" ~ `+`(., )
  )) {
    expect_error(
      ergm_spec(~edges, list(), constraints), "a sum with a missing operand",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
  expect_identical(
    ergm_spec(quote(~ edges + isolates), list()),
    ergm_spec(~ edges + isolates, list())
  )
})

test_that("a constraint's left-hand side names ergm's proposal, then goes", {
  spec_of <- function(constraints) {
    ergm_spec(~edges, blocks_attributes, constraints)
  }
  proposal <- "TNT"
  for (constraints in list("TNT" ~ ., proposal ~ ., quote("TNT" ~ .))) {
    expect_identical(
      spec_of(constraints), spec_of(NULL),
      label = deparse1(constraints)
    )
  }
  b_b <- spec_of(~ blocks("g", levels2 = 3))
  expect_length(b_b$definition$blocks, 1)
  for (constraints in list(
    "TNT" ~ blocks("g", levels2 = 3), "TNT" ~ . + blocks("g", levels2 = 3),
    proposal ~ blocks("g", levels2 = 3)
  )) {
    expect_identical(spec_of(constraints), b_b, label = deparse1(constraints))
  }
  for (constraints in list(
    undefined_proposal ~ ., 1 ~ ., c("TNT", "x") ~ ., NA_character_ ~ .,
    blocks_attributes ~ blocks("g", levels2 = 3)
  )) {
    expect_error(
      spec_of(constraints),
      "a left-hand side must be one string, the name of ergm's proposal",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
})

test_that("no proposal or term is evaluated before both structures pass", {
  n_evaluated <- 0
  mark <- function(x) {
    n_evaluated <<- n_evaluated + 1
    x
  }
  thrown <- function() stop("the proposal was evaluated")
  missing_operand <- list(
    function() ergm_spec(~edges, list(), mark("TNT") ~ `+`(., )),
    function() ergm_spec(~edges, list(), thrown() ~ `+`(., )),
    function() ergm_spec(~ nodefactor(mark("g")), list(g = 1:2), ~ `+`(., )),
    function() ergm_spec(~ `+`(edges, ), list(), thrown() ~ .),
    function() {
      from_ergm(list(formula = ~edges, constraints = mark("TNT") ~ `+`(., )))
    },
    function() {
      from_ergm(list(formula = ~edges, constraints = thrown() ~ `+`(., )))
    },
    function() {
      from_ergm(list(formula = ~ `+`(edges, ), constraints = mark("TNT") ~ .))
    }
  )
  for (convert in missing_operand) {
    expect_error(
      convert(), "a sum with a missing operand",
      class = "ergmkit_error", label = deparse1(body(convert))
    )
  }
  missing_side <- list(
    function() ergm_spec(~edges, list(), `~`(thrown(), )),
    function() from_ergm(list(formula = ~edges, constraints = `~`(thrown(), )))
  )
  for (convert in missing_side) {
    expect_error(
      convert(), "`constraints` must be NULL or a formula",
      class = "ergmkit_error", label = deparse1(body(convert))
    )
  }
  expect_identical(n_evaluated, 0)
  # a valid conversion evaluates each of its expressions once
  spec <- ergm_spec(
    ~ nodefactor(mark("g")), blocks_attributes,
    mark("TNT") ~ blocks(mark("g"), levels2 = 3)
  )
  expect_length(spec$definition$blocks, 1)
  expect_identical(n_evaluated, 3)
})

test_that("a missing operand in parentheses is refused before anything runs", {
  marks <- new.env()
  marks$count <- 0
  mark <- function(x) {
    marks$count <- marks$count + 1
    x
  }
  model <- ~ nodefactor(mark("g"))
  # right and left operands missing, then within nested groups
  constraints <- list(
    mark("TNT") ~ (`+`(., )),
    mark("TNT") ~ (`+`(, .)),
    mark("TNT") ~ . + ((blocks(mark("g")) + (`+`(., ))))
  )
  formulas <- list(
    ~ nodefactor(mark("g")) + (`+`(edges, )),
    ~ nodefactor(mark("g")) + (`+`(, edges)),
    ~ nodefactor(mark("g")) + ((edges + (`+`(isolates, ))))
  )
  refuses <- function(convert, malformed) {
    expect_error(
      convert(), "a sum with a missing operand",
      class = "ergmkit_error", label = deparse1(malformed)
    )
  }
  for (malformed in constraints) {
    refuses(function() ergm_spec(model, list(g = 1:2), malformed), malformed)
    refuses(function() {
      from_ergm(list(formula = model, constraints = malformed))
    }, malformed)
  }
  for (malformed in formulas) {
    refuses(function() {
      ergm_spec(malformed, list(g = 1:2), mark("TNT") ~ .)
    }, malformed)
    refuses(function() {
      from_ergm(list(formula = malformed, constraints = mark("TNT") ~ .))
    }, malformed)
  }
  expect_identical(marks$count, 0)
  # a group without a missing operand stays one term, refused as before
  expect_error(
    ergm_spec(~ edges + (isolates), list()), "unsupported term: (isolates)",
    fixed = TRUE, class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~edges, blocks_attributes, ~ (blocks("g", levels2 = 3))),
    "unsupported constraint: (blocks(",
    fixed = TRUE, class = "ergmkit_error"
  )
  skip_if_not_installed("ergm")
  nw <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  fit <- suppressMessages(ergm::ergm(nw ~ edges))
  for (malformed in constraints) {
    with_malformed <- fit
    with_malformed$constraints <- malformed
    refuses(function() from_ergm(with_malformed), malformed)
  }
  for (malformed in formulas) {
    with_malformed <- fit
    with_malformed$formula <- malformed
    refuses(function() from_ergm(with_malformed), malformed)
  }
  expect_identical(marks$count, 0)
})

test_that("from_ergm() evaluates a fit's proposal and blocks() once", {
  skip_if_not_installed("ergm")
  old <- options(ergm.loglik.warn_dyads = FALSE)
  on.exit(options(old))
  n_evaluated <- 0
  mark <- function(x) {
    n_evaluated <<- n_evaluated + 1
    x
  }
  nw <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = mark("TNT") ~ blocks(mark("g"), levels2 = 3)
  ))
  for (node_attributes in list(NULL, blocks_attributes)) {
    n_evaluated <- 0
    converted <- from_ergm(fit, node_attributes)
    expect_length(converted$spec$definition$blocks, 1)
    expect_identical(n_evaluated, 2, label = deparse1(node_attributes))
  }
})

test_that("from_ergm() reads a fit's proposal as ergm_spec() does", {
  skip_if_not_installed("ergm")
  old <- options(ergm.loglik.warn_dyads = FALSE)
  on.exit(options(old))
  nw <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  for (constraints in list(
    list(with_proposal = "TNT" ~ ., without = ~.),
    list(
      with_proposal = "TNT" ~ blocks("g", levels2 = 3),
      without = ~ blocks("g", levels2 = 3)
    )
  )) {
    label <- deparse1(constraints$with_proposal)
    fit <- suppressMessages(
      ergm::ergm(nw ~ edges, constraints = constraints$with_proposal)
    )
    direct <- ergm_spec(fit$formula, fit$network, fit$constraints)
    expect_identical(from_ergm(fit)$spec, direct, label = label)
    expect_identical(
      ergm_spec(fit$formula, fit$network, constraints$without), direct,
      label = label
    )
  }
})

test_that("`.` alone is no constraint, and a call of `.` is refused", {
  blocks_of <- function(constraints) {
    ergm_spec(~edges, blocks_attributes, constraints)$definition$blocks
  }
  a_a <- list(list(attr = "g", pairs = list(list("A", "A"))))
  expect_identical(blocks_of(~ . + blocks("g", levels2 = 1)), a_a)
  for (constraints in list(~ .(bogus = 1), ~ .(), ~ . + .(1))) {
    expect_error(
      blocks_of(constraints), "unsupported constraint: \\.\\(",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
})

test_that("blocks() checks levels2 even when levels selects no level", {
  blocks_of <- function(constraints) {
    ergm_spec(~edges, blocks_attributes, constraints)$definition$blocks
  }
  for (constraints in list(
    ~ blocks("g", levels = FALSE),
    ~ blocks("g", levels = FALSE, levels2 = NULL),
    ~ blocks("g", levels = FALSE, levels2 = TRUE),
    ~ blocks("g", levels = FALSE, levels2 = FALSE),
    ~ blocks("g", levels = character(), levels2 = NULL)
  )) {
    expect_null(blocks_of(constraints), label = deparse1(constraints))
  }
  for (constraints in list(
    ~ blocks("g", levels = FALSE, levels2 = "invalid"),
    ~ blocks("g", levels = FALSE, levels2 = I(1)),
    ~ blocks("g", levels = FALSE, levels2 = matrix(TRUE))
  )) {
    expect_error(
      blocks_of(constraints), "levels2: NULL, logicals or positions",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
  for (constraints in list(
    ~ blocks("g", levels = FALSE, levels2 = 1),
    ~ blocks("g", levels = FALSE, levels2 = -1),
    ~ blocks("g", levels = FALSE, levels2 = c(TRUE, TRUE))
  )) {
    expect_error(
      blocks_of(constraints), "blocks\\(\\): levels2",
      class = "ergmkit_error", label = deparse1(constraints)
    )
  }
})

test_that("a JSON text that is not a spec is an ergmkit_error", {
  for (text in c("1", '{"attributes":[1]}', "[]", '{"ergmkit":1}')) {
    expect_error(parse_spec(text), "model spec",
      class = "ergmkit_error",
      label = text
    )
  }
})

test_that("a term or constraint that is not a call of a name is refused", {
  expect_error(
    ergm_spec(~ offset(NULL), list()), "unsupported term: offset\\(NULL\\)",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ nodefactor(NULL), list()),
    "unsupported term: nodefactor\\(NULL\\) \\(attr: NULL\\)",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~ ergm::nodefactor("g"), blocks_attributes),
    "unsupported term: ergm::nodefactor",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~1, list()), "unsupported term: 1",
    class = "ergmkit_error"
  )
  expect_error(
    ergm_spec(~edges, blocks_attributes, ~ ergm::blocks("g")),
    "unsupported constraint: ergm::blocks",
    class = "ergmkit_error"
  )
})

test_that("from_ergm() evaluates the blocks() arguments once", {
  skip_if_not_installed("ergm")
  nw <- blocks_network(cbind(c(1, 2, 4), c(2, 5, 7)))
  set.seed(4)
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", levels2 = sample(c(1, 3), 1))
  ))
  b_b <- list(list(attr = "g", pairs = list(list("B", "B"))))
  set.seed(4)
  expect_identical(from_ergm(fit)$spec$definition$blocks, b_b)
  set.seed(4)
  expect_identical(
    from_ergm(fit, blocks_attributes)$spec$definition$blocks, b_b
  )
})

test_that("blocked dyads are counted whatever the attributes' names", {
  skip_if_not_installed("ergm")
  between <- cbind(c(2, 4), c(5, 7))
  nw <- network::network.initialize(8, directed = FALSE)
  nw <- network::set.vertex.attribute(nw, "sep", blocks_attributes$g)
  nw <- network::set.vertex.attribute(
    nw, "g", rep(c("A", "A\rB"), each = 4)
  )
  nw <- network::set.vertex.attribute(
    nw, "h", rep(c("B\rC", "C"), each = 4)
  )
  nw <- network::add.edges(nw, between[, 1], between[, 2])
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("sep", levels2 = 3)
  ))
  expect_identical(
    from_ergm(fit)$spec$definition$blocks,
    list(list(attr = "sep", pairs = list(list("B", "B"))))
  )
  fit <- suppressMessages(ergm::ergm(nw ~ edges,
    constraints = ~ blocks("g", levels2 = 1) + blocks("h", levels2 = 3)
  ))
  expect_identical(fit$info$n_info_dyads, 16)
  expect_length(from_ergm(fit)$spec$definition$blocks, 2)
})

test_that("blocked dyads beyond the integer range are counted exactly", {
  skip_if_not_installed("networkLite")
  n_per_level <- 47000
  network <- networkLite::networkLite(2 * n_per_level, directed = FALSE)
  network <- network::set.vertex.attribute(
    network, "g", rep(c("A", "B"), each = n_per_level)
  )
  constraints <- frozen_constraints(~ blocks("g", levels2 = 2))
  node_attributes <- node_attribute_list(network)
  levels_of <- attribute_levels_lookup(node_attributes)
  expect_identical(
    n_blocked_dyads(
      compile_blocks(constraints, levels_of), node_attributes, levels_of
    ),
    2209000000
  )
  fit <- list(
    network = network, info = list(n_info_dyads = 2208953000, obs = FALSE)
  )
  expect_null(check_fitted_network(fit, constraints, NULL))
})
