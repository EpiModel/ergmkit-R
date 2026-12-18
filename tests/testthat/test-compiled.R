## A compiled model synced with compiled_sync() through churn, then shuffled,
## runs the chains of simulate_stergm() with the same inputs and seeds.
test_that("a synced model steps as one-call simulations do", {
  set.seed(2)
  n_nodes <- 300
  node_attributes <- list(
    race = sample(c("B", "H", "W"), n_nodes, TRUE),
    deg = sample(0:3, n_nodes, TRUE),
    age = runif(n_nodes, 18, 65)
  )
  formation <- ergm_spec(
    ~ edges + nodematch("race") + nodefactor("deg") + absdiff("age") +
      concurrent,
    node_attributes
  )
  persistence <- ergm_spec(~ edges + nodematch("deg"), node_attributes)
  coef_formation <- c(-6.5, 0.6, 0, 0.1, 0.2, 0.3, -0.03, -0.5)
  coef_persistence <- c(3, 0.4)
  edgelist <- simulate_exact(
    n_nodes, ergm_spec(~edges, node_attributes), -5, node_attributes,
    seed = 2
  )
  model <- compile_stergm(
    edgelist, n_nodes, formation, persistence,
    coef_formation, coef_persistence, node_attributes
  )
  expect_output(print(model), "300 nodes")
  for (step in 1:10) {
    if (step %% 2 == 0) {
      departed <- sort(sample(n_nodes, 4))
      kept_edges <- !(edgelist[, 1] %in% departed | edgelist[, 2] %in% departed)
      shift <- function(v) v - findInterval(v, departed)
      edgelist <- cbind(
        shift(edgelist[kept_edges, 1]), shift(edgelist[kept_edges, 2])
      )
      arrivals <- list(
        race = sample(c("B", "H", "W"), 3, TRUE),
        deg = sample(0:3, 3, TRUE),
        age = runif(3, 18, 65)
      )
      node_attributes <- Map(
        function(x, y) c(x[-departed], y),
        node_attributes, arrivals[names(node_attributes)]
      )
      n_nodes <- n_nodes - 4 + 3
    }
    changed <- sample(n_nodes, 15)
    node_attributes$deg[changed] <- sample(0:3, 15, TRUE)
    if (step == 5) node_attributes$age <- node_attributes$age + 0.1
    compiled_sync(
      model, if (step %% 3 == 0) as.integer(n_nodes) else n_nodes,
      node_attributes, edgelist
    )
    compiled_set_coefs(model, coef_formation, coef_persistence)
    one_call <- simulate_stergm(edgelist, n_nodes, formation, persistence,
      coef_formation, coef_persistence, node_attributes,
      seed = 200 + step
    )
    kept <- compiled_step(model, seed = 200 + step)
    expect_identical(kept, one_call, label = paste("step", step))
    edgelist <- one_call
  }
  expect_gt(nrow(edgelist), 20)
  # any order is right: the nodes shuffled, the network with them
  shuffled <- sample(n_nodes)
  position <- order(shuffled)
  shuffled_edgelist <- cbind(
    position[edgelist[, 1]], position[edgelist[, 2]]
  )
  shuffled_attributes <- lapply(node_attributes, function(x) x[shuffled])
  compiled_sync(model, n_nodes, shuffled_attributes, shuffled_edgelist)
  # refused syncs, which leave the model as it was
  expect_error(
    compiled_sync(model, n_nodes, list(race = node_attributes$race), edgelist),
    "no attribute `age`|no attribute `deg`",
    class = "ergmkit_error"
  )
  expect_error(
    compiled_sync(model, n_nodes + 1, node_attributes, edgelist),
    sprintf("values for %d nodes", n_nodes + 1),
    class = "ergmkit_error"
  )
  # n_nodes as a vector of ids, NA, a fraction, negative, a logical
  for (n_nodes_given in list(seq_len(n_nodes), NA, n_nodes + 0.5, -1, TRUE)) {
    expect_error(
      compiled_sync(model, n_nodes_given, node_attributes, edgelist),
      "n_nodes: one whole number from 0 to 2147483647 expected, got",
      class = "ergmkit_error"
    )
  }
  expect_identical(
    compiled_step(model, seed = 9),
    simulate_stergm(shuffled_edgelist, n_nodes, formation, persistence,
      coef_formation, coef_persistence, shuffled_attributes,
      seed = 9
    )
  )
  node_attributes$race[3] <- "Q"
  expect_error(
    compiled_sync(model, n_nodes, node_attributes, edgelist),
    'node 3 has the value "Q", not one of the levels',
    class = "ergmkit_error"
  )
})

## The same inputs, rows in their order, and seed give the same draws; compiled
## again from a step's sorted edges, a model may draw unlike the kept one
test_that("seeded draws follow the inputs, the rows' order among them", {
  formation <- ergm_spec(~edges, list())
  control <- stergm_control(per_node = 1 / 3)
  compile <- function(edgelist) {
    compile_stergm(edgelist, 3, formation, NULL, -100, NULL, list(), control)
  }
  one_call <- function(edgelist, seed) {
    simulate_stergm(edgelist, 3, formation, NULL, -100, NULL, list(), control,
      seed = seed
    )
  }
  start <- rbind(c(1, 3), c(2, 3), c(1, 2))
  kept <- compile(start)
  first <- compiled_step(kept, seed = 1)
  expect_identical(first, one_call(start, 1))
  continued <- compiled_step(kept, seed = 1)
  rebuilt <- compiled_step(compile(first), seed = 1)
  expect_identical(rebuilt, one_call(first, 1))
  # one proposal a step, at -100: each removes an edge, here not the same one
  expect_identical(nrow(continued), 1L)
  expect_false(identical(continued, rebuilt))
  # synced, a kept model steps as a model compiled on the same rows
  synced <- compile(start)
  invisible(compiled_step(synced, seed = 5))
  compiled_sync(synced, 3, list(), first)
  expect_identical(compiled_step(synced, seed = 1), rebuilt)
  compiled_sync(synced, 3, list(), start)
  expect_identical(compiled_step(synced, seed = 1), first)
})

test_that("a model that reads no attribute syncs to a new number of nodes", {
  formation <- ergm_spec(~edges, list())
  model <- compile_stergm(
    NULL, 50, formation, NULL, -3, NULL, list(),
    stergm_control(discordance_fraction = 0)
  )
  edgelist <- cbind(c(1, 60), c(2, 70))
  compiled_sync(model, 70, list(), edgelist)
  expect_identical(summary(model)$n_nodes, 70L)
  expect_identical(
    compiled_step(model, seed = 3),
    simulate_stergm(edgelist, 70, formation, NULL, -3, NULL, list(),
      control = stergm_control(discordance_fraction = 0), seed = 3
    )
  )
})

test_that("compiled models refuse what they fix", {
  node_attributes <- list(race = rep(c("B", "W"), 25))
  formation <- ergm_spec(~ edges + nodematch("race"), node_attributes)
  model <- compile_stergm(
    NULL, 50, formation, NULL, c(-3, -Inf), NULL,
    node_attributes, stergm_control(discordance_fraction = 0)
  )
  expect_error(
    compiled_set_coefs(model, c(-3, 1)), "structural zeros",
    class = "ergmkit_error"
  )
  expect_error(
    compiled_set_coefs(model, c(-3, -Inf), 2), "persistence coefficients",
    class = "ergmkit_error"
  )
  node_attributes$race[1] <- "Q"
  expect_error(
    compiled_sync(model, 50, node_attributes, NULL),
    'the value "Q", not one of the levels',
    class = "ergmkit_error"
  )
  # a persistence model is its spec and coefficients, both or neither
  expect_error(
    compile_stergm(NULL, 50, formation, NULL, c(-3, 0), 2, node_attributes),
    "both, or neither",
    class = "ergmkit_error"
  )
})

test_that("the sampler is fixed at compilation, and shown", {
  node_attributes <- list(race = rep(c("B", "W"), 25))
  formation <- ergm_spec(~ edges + nodematch("race"), node_attributes)
  persistence <- ergm_spec(~edges, node_attributes)
  model <- compile_stergm(
    NULL, 50, formation, persistence, c(-3, 0.5), 2,
    node_attributes, stergm_control(separable = TRUE, per_node = 1)
  )
  model_summary <- summary(model)
  expect_s3_class(model_summary, "summary.ergmkit_compiled")
  expect_identical(
    unclass(model_summary)[c("sampler", "stopping_rule", "per_node")],
    list(sampler = "separable", stopping_rule = "per_node", per_node = 1)
  )
  expect_identical(
    unclass(model_summary)[c("n_nodes", "n_types_formation")],
    list(n_nodes = 50L, n_types_formation = 2L)
  )
  expect_output(print(model), "the separable step, 1 proposals per node")
  # proposals can change; the sampler cannot: no silent switch to tergm's chain
  compiled_set_control(model, stergm_control(separable = TRUE, per_node = 2))
  expect_identical(summary(model)$per_node, 2)
  expect_error(
    compiled_set_control(model, stergm_control(per_node = 2)),
    "fixed when the model is compiled",
    class = "ergmkit_error"
  )
  expect_identical(summary(model)$sampler, "separable")
  chain <- compile_stergm(
    NULL, 50, formation, persistence, c(-3, 0.5), 2,
    node_attributes
  )
  expect_identical(
    unclass(summary(chain))[c("sampler", "stopping_rule")],
    list(sampler = "chain", stopping_rule = "tergm")
  )
  expect_true(is.na(summary(chain)$per_node))
  expect_output(print(chain), "tergm's chain, tergm's adaptive rule")
  exact <- compile_stergm(
    NULL, 50, formation, NULL, c(-3, 0.5), NULL,
    node_attributes, stergm_control(exact = "types")
  )
  expect_identical(summary(exact)$sampler, "exact: types")
  expect_output(print(exact), "an exact draw by types at every step")
})

test_that("a model saved and restored is an error, not a crash", {
  model <- compile_stergm(NULL, 50, ergm_spec(~edges, list()), NULL, -3,
    NULL, list(),
    control = stergm_control(exact = "thinning")
  )
  restored <- unserialize(serialize(model, NULL))
  expect_error(summary(restored), "pointer is invalid", class = "ergmkit_error")
  expect_error(
    compiled_step(restored, seed = 1), "pointer is invalid",
    class = "ergmkit_error"
  )
  expect_output(print(restored), "invalid pointer")
})

## A draw whose rate of candidates overflows (coefficients too large for the
## nodes) is an ergmkit_error naming the step, and leaves the network as it was
test_that("an overflowing exact draw is an error that keeps the network", {
  model <- compile_stergm(NULL, 50, ergm_spec(~edges, list()), NULL, -3,
    node_attributes = list(), control = stergm_control(exact = "thinning")
  )
  before <- compiled_step(model, seed = 1)
  expect_gt(nrow(before), 0)
  compiled_set_coefs(model, 800)
  expect_error(
    compiled_step(model, n_steps = 2, seed = 2), "step 1 of 2: .*overflows",
    class = "ergmkit_error"
  )
  expect_identical(summary(model)$n_edges, nrow(before))
})

## A number of proposals per node reaches the engine as the same double, and a
## step makes it times the nodes, rounded half away from zero
test_that("proposals per node are exact at the rounding boundary", {
  edges_only <- ergm_spec(~edges, list())
  proposals <- function(per_node) {
    model <- compile_stergm(
      NULL, 6, edges_only, NULL, -1, NULL, list(),
      stergm_control(per_node = per_node)
    )
    expect_identical(summary(model)$per_node, per_node)
    attr(compiled_step(model, seed = 1), "n_proposals")
  }
  # 5.5 / 6 times 6 nodes is 5.5; its neighbouring doubles, below and above
  around_half <- 5.5 / 6 + c(-1, 0, 1) * 2^-53
  expect_identical(vapply(around_half, proposals, 0L), c(5L, 6L, 6L))
  expect_identical(proposals(0.75), 5L)
})
