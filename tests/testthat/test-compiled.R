## A compiled STERGM kept from step to step and synced with compiled_sync():
## ids, attributes (integers and doubles) and the network,
## departures anywhere and arrivals last. It runs the chains of
## simulate_stergm() (a model compiled for one call) with the same inputs and
## seeds.
test_that("a synced model steps as one-call simulations do", {
  set.seed(2)
  n_nodes <- 300
  node_attributes <- list(
    race = sample(1:3, n_nodes, TRUE),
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
  ids <- seq_len(n_nodes)
  last_id <- n_nodes
  edgelist <- simulate_exact(
    n_nodes, ergm_spec(~edges, node_attributes), -5, node_attributes,
    seed = 2
  )
  model <- compile_stergm(edgelist, n_nodes, formation, persistence,
    coef_formation, coef_persistence, node_attributes,
    ids = ids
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
        race = sample(1:3, 3, TRUE),
        deg = sample(0:3, 3, TRUE),
        age = runif(3, 18, 65)
      )
      node_attributes <- Map(
        function(x, y) c(x[-departed], y),
        node_attributes, arrivals[names(node_attributes)]
      )
      ids <- c(ids[-departed], last_id + 1:3)
      last_id <- last_id + 3
      n_nodes <- n_nodes - 4 + 3
    }
    changed <- sample(n_nodes, 15)
    node_attributes$deg[changed] <- sample(0:3, 15, TRUE)
    if (step == 5) node_attributes$age <- node_attributes$age + 0.1
    compiled_sync(
      model, if (step %% 3 == 0) as.numeric(ids) else ids, node_attributes,
      edgelist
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
  # any order is right: the nodes reversed, the network with them
  reversed_edgelist <- cbind(
    n_nodes + 1L - edgelist[, 2], n_nodes + 1L - edgelist[, 1]
  )
  reversed_attributes <- lapply(node_attributes, rev)
  compiled_sync(model, rev(ids), reversed_attributes, reversed_edgelist)
  expect_identical(
    compiled_step(model, seed = 9),
    simulate_stergm(reversed_edgelist, n_nodes, formation, persistence,
      coef_formation, coef_persistence, reversed_attributes,
      seed = 9
    )
  )
  expect_error(
    compiled_sync(model, ids, list(race = node_attributes$race), edgelist),
    "no attribute `age`|no attribute `deg`",
    class = "ergmkit_error"
  )
  as_strings <- node_attributes
  as_strings$race <- as.character(as_strings$race)
  expect_error(
    compiled_sync(model, ids, as_strings, edgelist),
    "attribute `race`: not numbers",
    class = "ergmkit_error"
  )
  # a numeric attribute as a factor: its integers are codes, not values
  as_factor <- node_attributes
  as_factor$age <- factor(round(as_factor$age))
  expect_error(
    compiled_sync(model, ids, as_factor, edgelist),
    "attribute `age`: not numbers",
    class = "ergmkit_error"
  )
  expect_error(
    compiled_sync(model, factor(ids), node_attributes, edgelist),
    "ids: not a numeric vector",
    class = "ergmkit_error"
  )
  node_attributes$race[3] <- 9L
  expect_error(
    compiled_sync(model, ids, node_attributes, edgelist),
    "node 3 has the value 9, not one of the levels",
    class = "ergmkit_error"
  )
})

test_that("compiled models refuse what they fix", {
  node_attributes <- list(race = rep(1:2, 25))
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
  node_attributes$race[1] <- 9L
  expect_error(
    compiled_sync(model, 1:50, node_attributes, NULL),
    "the value 9, not one of the levels",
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
  node_attributes <- list(race = rep(1:2, 25))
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
