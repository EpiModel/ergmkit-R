test_that("exact draws are on target, by thinning and by types", {
  x <- test_network(n_nodes = 200)
  spec <- ergm_spec(
    ~ edges + nodefactor("race") + nodematch("grp"), x$node_attributes
  )
  coef <- c(-5, 0, 0.4, 0.8, 1)
  # the expected number of edges, summed over dyads
  pairs <- t(combn(x$n_nodes, 2))
  code <- match(x$node_attributes$race, c("B", "H", "W"))
  race_effect <- c(0, 0.4, 0.8)
  grp <- x$node_attributes$grp
  same_grp <- grp[pairs[, 1]] == grp[pairs[, 2]]
  eta <- coef[1] + race_effect[code[pairs[, 1]]] +
    race_effect[code[pairs[, 2]]] + coef[5] * same_grp
  p <- stats::plogis(eta)
  for (method in c("thinning", "types")) {
    set.seed(1)
    n_edges <- replicate(300, nrow(simulate_exact(
      x$n_nodes, spec, coef, x$node_attributes, method
    )))
    z <- (mean(n_edges) - sum(p)) / sqrt(sum(p * (1 - p)) / length(n_edges))
    expect_lt(abs(z), 4, label = method)
  }
  edgelist <- simulate_exact(
    x$n_nodes, spec, coef, x$node_attributes,
    seed = 5
  )
  expect_true(all(edgelist[, 1] < edgelist[, 2]))
  expect_false(is.unsorted(edgelist[, 1] * 1e6 + edgelist[, 2]))
  expect_error(
    simulate_exact(x$n_nodes, spec, coef, x$node_attributes, "bogus"),
    "unknown variant `bogus`",
    class = "ergmkit_error"
  )
})

test_that("an exact draw takes one method, and never falls back to a chain", {
  independent <- ergm_spec(~edges, list())
  dependent <- ergm_spec(~ edges + concurrent, list())
  draw <- function(spec, coef, ...) {
    simulate_exact(20, spec, coef, list(), ..., seed = 1)
  }
  for (method in list(NULL, NA_character_, c("thinning", "types"), 1)) {
    expect_error(
      draw(independent, -1, method = method), "`method` must be one string",
      class = "ergmkit_error"
    )
    expect_error(
      draw(dependent, c(-3, 0), method = method),
      "`method` must be one string",
      class = "ergmkit_error"
    )
  }
  by_thinning <- draw(independent, -1)
  expect_identical(by_thinning, draw(independent, -1, method = "thinning"))
  expect_null(attr(by_thinning, "n_proposals"))
  expect_identical(ncol(draw(independent, -1, method = "types")), 2L)
  for (method in c("thinning", "types")) {
    expect_error(
      draw(dependent, c(-3, 0), method = method), "dyad-independent",
      class = "ergmkit_error"
    )
  }
  expect_error(
    draw(dependent, c(-3, 0)), "dyad-independent",
    class = "ergmkit_error"
  )
})

test_that("a method is sent as a plain string; the engine names a wrong one", {
  spec <- ergm_spec(~edges, list())
  draw <- function(method) {
    simulate_exact(20, spec, -1, list(), method = method, seed = 1)
  }
  by_thinning <- draw("thinning")
  by_types <- draw("types")
  expect_identical(draw(noquote("thinning")), by_thinning)
  expect_identical(draw(I("thinning")), by_thinning)
  expect_identical(draw(c(name = "types")), by_types)
  expect_identical(
    draw(structure("types", class = c("glue", "character"))), by_types
  )
  expect_identical(stergm_control(exact = noquote("types"))$exact, "types")
  for (method in list("bogus", noquote("bogus"))) {
    expect_error(
      draw(method), "unknown variant `bogus`",
      class = "ergmkit_error"
    )
    expect_error(
      compile_stergm(
        NULL, 20, spec, NULL, -1, NULL, list(), stergm_control(exact = method)
      ),
      "unknown variant `bogus`",
      class = "ergmkit_error"
    )
  }
})

test_that("numeric attributes need thinning; blocks are never edges", {
  x <- test_network(n_nodes = 200)
  spec <- ergm_spec(~ edges + absdiff("age"), x$node_attributes)
  expect_gt(
    nrow(simulate_exact(x$n_nodes, spec, c(-3, -0.02), x$node_attributes)), 0
  )
  expect_error(
    simulate_exact(x$n_nodes, spec, c(-3, -0.02), x$node_attributes, "types"),
    "categorical"
  )
  blocked <- ergm_spec(
    ~edges, x$node_attributes, ~ blocks("race", levels2 = TRUE)
  )
  # every pair of levels blocked: no edge at all
  expect_identical(
    nrow(simulate_exact(x$n_nodes, blocked, -1, x$node_attributes)), 0L
  )
  across_races <- ergm_spec(
    ~edges, x$node_attributes, ~ blocks("race", levels2 = c(1, 3, 6))
  )
  edgelist <- simulate_exact(x$n_nodes, across_races, -2, x$node_attributes)
  expect_gt(nrow(edgelist), 0)
  race <- x$node_attributes$race
  expect_true(all(race[edgelist[, 1]] != race[edgelist[, 2]]))
})

test_that("a draw by types takes at most 2,048 combinations of levels", {
  draw <- function(node_attributes, method) {
    spec <- ergm_spec(
      ~ edges + nodefactor("a") + nodefactor("b"), node_attributes
    )
    coef <- c(-3, rep(0, length(spec$names) - 1))
    n_nodes <- length(node_attributes$a)
    simulate_exact(n_nodes, spec, coef, node_attributes, method, seed = 1)
  }
  at_limit <- list(a = rep(1:32, 2), b = 1:64)
  expect_identical(ncol(draw(at_limit, "types")), 2L)
  beyond <- list(a = 1:50, b = 1:50)
  expect_error(
    draw(beyond, "types"), "more than 2048 combinations",
    class = "ergmkit_error"
  )
  expect_identical(ncol(draw(beyond, "thinning")), 2L)
})

test_that("STERGM steps are reproducible and on scale", {
  x <- test_network(n_nodes = 500, n_edges = 0)
  formation <- ergm_spec(
    ~ edges + nodematch("race") + concurrent, x$node_attributes
  )
  persistence <- ergm_spec(~edges, x$node_attributes)
  # formation for mean degree about 0.8 at duration 20 (edges dissolve at 1/20)
  coef_formation <- c(log(200 / 20 / choose(500, 2)), 0.5, -0.5)
  run <- function(seed) {
    edgelist <- NULL
    for (step in 1:150) {
      edgelist <- simulate_stergm(edgelist, x$n_nodes, formation, persistence,
        coef_formation, log(19), x$node_attributes,
        seed = seed + step
      )
    }
    edgelist
  }
  first <- run(10)
  expect_identical(first, run(10))
  expect_gt(nrow(first), 100)
  expect_lt(nrow(first), 400)
  set.seed(3)
  stepped <- simulate_stergm(first, x$n_nodes, formation, persistence,
    coef_formation, log(19), x$node_attributes,
    n_steps = 3
  )
  set.seed(3)
  expect_identical(
    simulate_stergm(first, x$n_nodes, formation, persistence, coef_formation,
      log(19), x$node_attributes,
      n_steps = 3
    ),
    stepped
  )
  expect_length(attr(stepped, "n_proposals"), 3)
  expect_true(all(attr(stepped, "n_proposals") >= 1000))
  # formation alone, from the current network (EpiModel's duration-1 networks)
  formation_alone <- simulate_stergm(
    first, x$n_nodes, formation, NULL,
    coef_formation, NULL, x$node_attributes,
    stergm_control(discordance_fraction = 0)
  )
  expect_true(is.matrix(formation_alone))
})

test_that("inputs are checked by the engine", {
  x <- test_network(n_nodes = 50, n_edges = 0)
  formation <- ergm_spec(~ edges + nodefactor("race"), x$node_attributes)
  simulate <- function(edgelist, coef, node_attributes = x$node_attributes) {
    simulate_stergm(
      edgelist, x$n_nodes, formation, NULL, coef, NULL,
      node_attributes
    )
  }
  expect_error(
    simulate(NULL, c(-3, 0)), "coefficients",
    class = "ergmkit_error"
  )
  expect_error(
    simulate(cbind(1, 1), c(-3, 0, 0, 0)), "edge 1",
    class = "ergmkit_error"
  )
  expect_error(
    simulate(rbind(c(1, 2), c(2, 1)), c(-3, 0, 0, 0)),
    "edge 2: \\(2, 1\\) given twice",
    class = "ergmkit_error"
  )
  bad <- x$node_attributes
  bad$race[3] <- "Q"
  expect_error(
    simulate(NULL, c(-3, 0, 0, 0), bad), 'value "Q", not one of the levels',
    class = "ergmkit_error"
  )
  # coefficients are numbers as given: integers too, nothing converted
  expect_identical(
    simulate_stergm(NULL, x$n_nodes, formation, NULL, c(-3, 0, 0, 0), NULL,
      x$node_attributes,
      seed = 1
    ),
    simulate_stergm(NULL, x$n_nodes, formation, NULL, c(-3L, 0L, 0L, 0L), NULL,
      x$node_attributes,
      seed = 1
    )
  )
  not_coefs <- list(
    c("-3", "0", "0", "0"), c(TRUE, FALSE, FALSE, FALSE),
    factor(c(-3, 0, 0, 0)), structure(c(-3, 0, 0, 0), class = "Date")
  )
  model <- compile_stergm(
    NULL, x$n_nodes, formation, NULL, c(-3, 0, 0, 0), NULL, x$node_attributes
  )
  not_numbers <- "the formation model's coefficients: numbers expected"
  for (coef in not_coefs) {
    expect_error(
      simulate_exact(x$n_nodes, formation, coef, x$node_attributes, seed = 1),
      not_numbers,
      class = "ergmkit_error", info = deparse(coef)
    )
    expect_error(
      simulate(NULL, coef), not_numbers,
      class = "ergmkit_error", info = deparse(coef)
    )
    expect_error(
      compiled_set_coefs(model, coef), not_numbers,
      class = "ergmkit_error", info = deparse(coef)
    )
  }
  persistence <- ergm_spec(~edges, x$node_attributes)
  expect_error(
    compile_stergm(
      NULL, x$n_nodes, formation, persistence, c(-3, 0, 0, 0), "2",
      x$node_attributes
    ),
    "the persistence model's coefficients: numbers expected",
    class = "ergmkit_error"
  )
})

test_that("edge and dyad endpoints are whole numbers, as given", {
  x <- test_network(n_nodes = 50, n_edges = 0)
  formation <- ergm_spec(~ edges + nodefactor("race"), x$node_attributes)
  simulate <- function(edgelist) {
    simulate_stergm(
      edgelist, x$n_nodes, formation, NULL, c(-3, 0, 0, 0), NULL,
      x$node_attributes,
      seed = 1
    )
  }
  expect_identical(
    simulate(cbind(c(1, 3), c(2, 4))), simulate(cbind(c(1L, 3L), c(2L, 4L)))
  )
  expect_error(
    simulate(cbind(c(1, 1.7), c(2, 3.2))),
    "edge 2: \\(1.7, 3.2\\) is not two distinct nodes from 1 to 50",
    class = "ergmkit_error"
  )
  expect_error(
    simulate(cbind(c(1, NA), c(2, 3))),
    "edge 2: \\(NA, 3\\) is not two distinct nodes",
    class = "ergmkit_error"
  )
  for (edgelist in list(cbind("1", "2"), cbind(TRUE, TRUE))) {
    expect_error(
      simulate(edgelist), "the edges: a matrix of numbers expected",
      class = "ergmkit_error", info = deparse(edgelist)
    )
  }
  # a data frame's columns can differ in type: a matrix has one
  for (edgelist in list(
    data.frame(tail = 1L, head = factor(2)), cbind(1, 2, 3), c(1, 2)
  )) {
    expect_error(
      simulate(edgelist), "`edgelist` must be a two-column matrix or NULL",
      class = "ergmkit_error", info = deparse(edgelist)
    )
  }
  expect_error(
    change_stats(formation, x$node_attributes, NULL, 50, cbind(1, 2.5)),
    "dyad 1: \\(1, 2.5\\) is not two distinct nodes",
    class = "ergmkit_error"
  )
})

test_that("n_nodes and n_steps are one whole number", {
  x <- test_network(n_nodes = 50, n_edges = 0)
  formation <- ergm_spec(~ edges + nodefactor("race"), x$node_attributes)
  coef <- c(-3, 0, 0, 0)
  # a vector, NA, a fraction, Inf, past R's integers, a logical, a string, a
  # factor, a date
  not_counts <- list(
    c(50, 51), NA, 50.5, Inf, 2^31, TRUE, "50", factor("50"),
    structure(50, class = "Date")
  )
  with_nodes <- list(
    compile_stergm = function(n_nodes) {
      compile_stergm(
        NULL, n_nodes, formation, NULL, coef, NULL, x$node_attributes
      )
    },
    simulate_stergm = function(n_nodes) {
      simulate_stergm(
        NULL, n_nodes, formation, NULL, coef, NULL, x$node_attributes,
        seed = 1
      )
    },
    simulate_exact = function(n_nodes) {
      simulate_exact(n_nodes, formation, coef, x$node_attributes, seed = 1)
    },
    change_stats = function(n_nodes) {
      change_stats(formation, x$node_attributes, NULL, n_nodes, cbind(1, 2))
    }
  )
  for (entry in names(with_nodes)) {
    for (n_nodes in c(not_counts, list(-1))) {
      expect_error(
        with_nodes[[entry]](n_nodes),
        "n_nodes: one whole number from 0 to 2147483647 expected, got",
        class = "ergmkit_error", info = paste(entry, deparse(n_nodes))
      )
    }
    expect_no_error(with_nodes[[entry]](50))
    expect_no_error(with_nodes[[entry]](50L))
  }
  # fewer than 2 nodes is the engine's refusal
  expect_error(
    with_nodes$compile_stergm(1), "at least 2",
    class = "ergmkit_error"
  )
  # numbers in messages as R prints them
  expect_error(
    with_nodes$compile_stergm(Inf), "got Inf$",
    class = "ergmkit_error"
  )
  # a power of 2 is exact everywhere: R parses a literal like 1e300 a few
  # units off where long double is double (macOS on arm64)
  expect_error(
    with_nodes$compile_stergm(-2^1000), "got -1\\.0715086071862673e\\+301$",
    class = "ergmkit_error"
  )

  model <- with_nodes$compile_stergm(50)
  for (n_steps in c(not_counts, list(0, -1))) {
    expect_error(
      compiled_step(model, n_steps, seed = 1),
      "n_steps: one whole number from 1 to 2147483647 expected, got",
      class = "ergmkit_error", info = deparse(n_steps)
    )
  }
  expect_error(
    simulate_stergm(
      NULL, 50, formation, NULL, coef, NULL, x$node_attributes,
      n_steps = 0
    ),
    "n_steps",
    class = "ergmkit_error"
  )
  expect_length(attr(compiled_step(model, 2, seed = 1), "n_proposals"), 2)
  expect_length(attr(compiled_step(model, 2L, seed = 1), "n_proposals"), 2)
})

test_that("tergm controls convert", {
  tergm_control <- list(
    MCMC.burnin.min = 2000, MCMC.burnin.max = 5e4, MCMC.burnin.pval = 0.2,
    MCMC.burnin.add = 1, MCMC.prop.args = list(discordance_fraction = 0.3)
  )
  control <- unclass(as_stergm_control(tergm_control))
  expect_identical(
    control[c(
      "min_proposals", "max_proposals", "p_value_threshold",
      "extra_proposals_factor", "discordance_fraction"
    )],
    list(
      min_proposals = 2000, max_proposals = 5e4, p_value_threshold = 0.2,
      extra_proposals_factor = 1, discordance_fraction = 0.3
    )
  )
  expect_null(control$per_node)
  expect_false(control$separable)
  expect_identical(
    as_stergm_control(tergm_control, 0)$discordance_fraction, 0
  )
  control <- as_stergm_control(tergm_control, 0,
    per_node = 2, separable = TRUE
  )
  expect_identical(c(control$per_node, control$separable), c(2, TRUE))
  # named, and said in words
  expect_identical(stergm_control(exact = "types")$exact, "types")
  expect_output(
    print(stergm_control(exact = "types")), "an exact draw by types"
  )
  expect_output(print(control), "the separable step, 2 proposals per node")
  expect_output(
    print(stergm_control()), "tergm's chain, tergm's adaptive rule"
  )
  expect_output(print(stergm_control()), "p_value_threshold 0.5")
  expect_error(
    stergm_control(separable = TRUE, exact = "types"), "not both",
    class = "ergmkit_error"
  )
})

test_that("controls never drop or replace a setting silently", {
  # a calibration that found no number gives NA: an error, not tergm's rule
  expect_error(
    stergm_control(per_node = NA), "calibration that found no number",
    class = "ergmkit_error"
  )
  expect_error(
    stergm_control(per_node = c(1, 2)), "one finite number",
    class = "ergmkit_error"
  )
  # a malformed setting is named before it becomes JSON
  malformed <- list(
    list(discordance_fraction = NA), list(discordance_fraction = NULL),
    list(min_proposals = "1000"), list(p_value_threshold = c(0.1, 0.2)),
    list(per_node = Inf)
  )
  for (settings in malformed) {
    expect_error(
      do.call(stergm_control, settings),
      paste0("`", names(settings), "` must be one finite number"),
      class = "ergmkit_error"
    )
  }
  expect_error(
    stergm_control(exact = c("thinning", "types")), "`exact` must be NULL",
    class = "ergmkit_error"
  )
  expect_error(
    stergm_control(exact = "thinning", per_node = 1), "without `per_node`",
    class = "ergmkit_error"
  )
  expect_error(
    as_stergm_control(list(MCMC.burnin.min = 1000)),
    "not a tergm control list",
    class = "ergmkit_error"
  )
  # the engine checks the settings' ranges, when a model takes the control
  x <- test_network(n_nodes = 50, n_edges = 0)
  formation <- ergm_spec(~edges, x$node_attributes)
  compile <- function(control) {
    compile_stergm(
      NULL, x$n_nodes, formation, NULL, -3, NULL,
      x$node_attributes, control
    )
  }
  expect_error(
    compile(stergm_control(per_node = -1)), "finite and positive",
    class = "ergmkit_error"
  )
  expect_error(
    compile(stergm_control(min_proposals = 1000.5)), "expected u32",
    class = "ergmkit_error"
  )
  expect_error(
    compile(stergm_control(exact = "bogus")), "unknown variant `bogus`",
    class = "ergmkit_error"
  )
  control <- stergm_control()
  control$per_node <- NA
  expect_error(
    compile(control), "calibration that found no number",
    class = "ergmkit_error"
  )
  control <- stergm_control()
  control$per_nod <- 2
  expect_error(
    compile(control), "unknown setting `per_nod`",
    class = "ergmkit_error"
  )
  expect_error(
    compile(c(1000, 1e5, 0.5, 1, 0.5, 0, 0)), "must come from stergm_control",
    class = "ergmkit_error"
  )
})

test_that("inactive settings stay in a control, checked only when sent", {
  x <- test_network(n_nodes = 50, n_edges = 0)
  formation <- ergm_spec(~edges, x$node_attributes)
  compile <- function(control) {
    compile_stergm(
      NULL, x$n_nodes, formation, NULL, -3, NULL,
      x$node_attributes, control
    )
  }
  tergm_control <- list(
    MCMC.burnin.min = 1000, MCMC.burnin.max = 1e5, MCMC.burnin.pval = 2,
    MCMC.burnin.add = 1
  )
  # with `per_node`, tergm's settings are kept but not sent
  control <- as_stergm_control(tergm_control, per_node = 2)
  expect_identical(control$p_value_threshold, 2)
  expect_false(any(grepl("p_value_threshold", capture.output(print(control)))))
  model <- compile(control)
  expect_identical(
    unclass(summary(model))[c("stopping_rule", "per_node")],
    list(stopping_rule = "per_node", per_node = 2)
  )
  # without `per_node`, the same settings are sent and checked
  expect_error(
    compiled_set_control(model, as_stergm_control(tergm_control)),
    "pval must be in",
    class = "ergmkit_error"
  )
  # with `exact`, they are sent and checked, as `discordance_fraction` is
  expect_error(
    compile(stergm_control(exact = "thinning", p_value_threshold = 2)),
    "pval must be in",
    class = "ergmkit_error"
  )
  expect_error(
    compile(stergm_control(exact = "thinning", discordance_fraction = 1)),
    "discordance_fraction must be in",
    class = "ergmkit_error"
  )
})

test_that("seeds are u32 only, and errors come back as R conditions", {
  x <- test_network(n_nodes = 50, n_edges = 0)
  formation <- ergm_spec(~edges, x$node_attributes)
  model <- compile_stergm(
    NULL, x$n_nodes, formation, NULL, -3, NULL,
    x$node_attributes, stergm_control(exact = "thinning")
  )
  expect_identical(
    compiled_step(model, seed = 2^32 - 1), compiled_step(model, seed = 2^32 - 1)
  )
  expect_identical(
    compiled_step(model, seed = 7), compiled_step(model, seed = 7L)
  )
  not_seeds <- list(
    2^32, -1, 1.5, NA, c(1, 2), factor("7"), "5", TRUE, Inf,
    structure(7, class = "Date")
  )
  for (seed in not_seeds) {
    expect_error(
      compiled_step(model, seed = seed),
      "seed: one whole number from 0 to 4294967295 expected, got",
      class = "ergmkit_error", info = deparse(seed)
    )
  }
  # an engine error is an `ergmkit_error` condition raised in R, not a panic
  expect_error(compiled_set_coefs(model, c(-3, 1)), class = "ergmkit_error")
  expect_error(compiled_set_coefs(model, c(-3, 1)), "coefficients")
})

## A value outside the levels is an error naming its node.
test_that("attributes are coded the same whatever their type", {
  set.seed(5)
  n_nodes <- 300
  node_attributes <- list(
    race = sample(c("B", "H", "W"), n_nodes, TRUE),
    deg = sample(0:3, n_nodes, TRUE),
    hiv = sample(c(TRUE, FALSE), n_nodes, TRUE)
  )
  formation <- ergm_spec(
    ~ edges + nodematch("race") + nodefactor("deg") + nodefactor("hiv"),
    node_attributes
  )
  coef <- c(-5, rep(0.2, length(formation$names) - 1))
  run <- function(coded) {
    simulate_stergm(NULL, n_nodes, formation, NULL, coef, NULL, coded,
      stergm_control(discordance_fraction = 0),
      n_steps = 3, seed = 2
    )
  }
  reference <- run(node_attributes)
  expect_gt(nrow(reference), 10)
  recoded <- function(...) modifyList(node_attributes, list(...))
  expect_identical(
    run(recoded(race = factor(node_attributes$race, c("W", "H", "B")))),
    reference
  )
  expect_identical(
    run(recoded(deg = as.numeric(node_attributes$deg))), reference
  )
  expect_identical(
    run(recoded(hiv = as.integer(node_attributes$hiv))), reference
  )
  bad <- node_attributes
  bad$deg[7] <- 9L
  expect_error(
    run(bad), "attribute `deg`: node 7 has the value 9, not one of the levels"
  )
  expect_error(
    run(node_attributes[c("race", "hiv")]), "attribute `deg` is missing"
  )
})

## Integer levels: the table lookup (integers, doubles), a factor and levels
## coded by value give the same chain, and the same error outside the levels.
test_that("integer levels: the same codes and errors on every path", {
  set.seed(7)
  n_nodes <- 300
  # a negative minimum and gaps in the range of the levels
  grp <- sample(c(-2L, 0L, 3L), n_nodes, TRUE)
  node_attributes <- list(grp = grp)
  spec_of <- function(node_attributes) {
    ergm_spec(
      ~ edges + nodematch("grp", diff = TRUE) + nodefactor("grp"),
      node_attributes
    )
  }
  formation <- spec_of(node_attributes)
  # distinct coefficients, so that codes swapped between levels change the chain
  coef <- c(-5, seq(-0.6, 0.6, length.out = length(formation$names) - 1))
  run <- function(coded, spec = formation) {
    simulate_stergm(NULL, n_nodes, spec, NULL, coef, NULL, coded,
      stergm_control(discordance_fraction = 0),
      n_steps = 3, seed = 4
    )
  }
  # levels that are not integers are coded by value, without the table
  halves <- list(grp = grp / 2)
  reference <- run(halves, spec_of(halves))
  expect_gt(nrow(reference), 10)
  expect_identical(run(list(grp = factor(grp, c(3, -2, 0)))), reference)
  expect_identical(run(node_attributes), reference)
  expect_identical(run(list(grp = as.numeric(grp))), reference)
  # -0 is 0, as in match()
  expect_identical(run(list(grp = ifelse(grp == 0L, -0, grp))), reference)

  outside <- function(value, node = 5) {
    coded <- as.numeric(grp)
    coded[node] <- value
    coded
  }
  error_of <- function(node, value) {
    sprintf(
      "attribute `grp`: node %d has the value %s, not one of the levels",
      node, value
    )
  }
  expect_error(run(list(grp = outside(1))), error_of(5, 1), fixed = TRUE)
  expect_error(run(list(grp = outside(2.5))), error_of(5, 2.5), fixed = TRUE)
  expect_error(run(list(grp = outside(NA))), error_of(5, "NA"), fixed = TRUE)
  expect_error(run(list(grp = outside(Inf))), error_of(5, "Inf"), fixed = TRUE)
  expect_error(run(list(grp = outside(4))), error_of(5, 4), fixed = TRUE)
  expect_error(
    run(list(grp = outside(1e19))), error_of(5, "1e+19"),
    fixed = TRUE
  )
  expect_error(
    run(list(grp = as.integer(outside(-3, node = 9)))), error_of(9, -3),
    fixed = TRUE
  )
  expect_error(
    run(list(grp = as.integer(outside(NA, node = 1)))), error_of(1, "NA"),
    fixed = TRUE
  )
})

## Proposals per node, and the separable step: its persistence model must be
## dyad-independent; a kept model steps it as the one-call simulation does.
test_that("per-node proposals and the separable step", {
  set.seed(6)
  n_nodes <- 400
  node_attributes <- list(race = sample(c("B", "H", "W"), n_nodes, TRUE))
  formation <- ergm_spec(
    ~ edges + nodematch("race") + concurrent, node_attributes
  )
  persistence <- ergm_spec(~ edges + nodematch("race"), node_attributes)
  coef_formation <- c(-6, 0.5, -0.5)
  coef_persistence <- c(3, 0.3)
  edgelist <- simulate_exact(
    n_nodes, ergm_spec(~edges, node_attributes), -5.5, node_attributes,
    seed = 1
  )
  stepped <- simulate_stergm(edgelist, n_nodes, formation, persistence,
    coef_formation, coef_persistence, node_attributes,
    stergm_control(per_node = 2),
    seed = 3
  )
  expect_identical(attr(stepped, "n_proposals"), 800L)
  control <- stergm_control(per_node = 1, separable = TRUE)
  separable <- simulate_stergm(edgelist, n_nodes, formation, persistence,
    coef_formation, coef_persistence, node_attributes, control,
    n_steps = 4, seed = 4
  )
  expect_identical(attr(separable, "n_proposals"), rep(400L, 4))
  expect_gt(nrow(separable), nrow(edgelist) / 2)
  model <- compile_stergm(
    edgelist, n_nodes, formation, persistence,
    coef_formation, coef_persistence, node_attributes, control
  )
  expect_identical(compiled_step(model, 4, seed = 4), separable)
  degree_persistence <- ergm_spec(~ edges + concurrent, node_attributes)
  expect_error(
    simulate_stergm(edgelist, n_nodes, formation, degree_persistence,
      coef_formation, c(3, -1), node_attributes, control,
      seed = 1
    ),
    "dyad-independent persistence"
  )
})
