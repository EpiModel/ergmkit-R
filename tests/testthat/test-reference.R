## Reference draws of the R entry points, pinned (AGENTS.md rule 21)

## The edges' number and an order-sensitive checksum (exact in doubles)
edgelist_digest <- function(edgelist) {
  rows <- seq_len(nrow(edgelist))
  c(
    n_edges = nrow(edgelist),
    checksum = sum((edgelist[, 1] * 1009 + edgelist[, 2]) * rows)
  )
}

reference_nodes <- function() {
  set.seed(11)
  n_nodes <- 300
  list(
    n_nodes = n_nodes,
    node_attributes = list(
      race = sample(c("B", "H", "W"), n_nodes, TRUE),
      deg = sample(0:3, n_nodes, TRUE),
      age = round(runif(n_nodes, 18, 65), 2),
      risk = factor(sample(c("lo", "hi"), n_nodes, TRUE))
    )
  )
}

reference_models <- function(node_attributes) {
  formation <- ergm_spec(
    ~ edges + nodematch("race") + nodefactor("deg") + absdiff("age") +
      concurrent + nodemix("risk"),
    node_attributes
  )
  list(
    formation = formation,
    persistence = ergm_spec(~ edges + nodematch("race"), node_attributes),
    dyad_independent = ergm_spec(
      ~ edges + nodematch("race") + nodefactor("deg"), node_attributes
    ),
    coef_formation = spec_coefs(formation, c(
      edges = -6.5, nodematch.race = 0.6, nodefactor.deg.1 = 0.1,
      nodefactor.deg.2 = 0.2, absdiff.age = -0.03, concurrent = -0.5,
      mix.risk.hi.lo = 0.3
    )),
    coef_persistence = c(3, 0.4)
  )
}

test_that("exact draws and one-call STERGM steps are the recorded ones", {
  nodes <- reference_nodes()
  n_nodes <- nodes$n_nodes
  node_attributes <- nodes$node_attributes
  models <- reference_models(node_attributes)
  start <- simulate_exact(
    n_nodes, ergm_spec(~edges, node_attributes), -5, node_attributes,
    seed = 1
  )
  expect_identical(
    edgelist_digest(start), c(n_edges = 306, checksum = 6397763185)
  )
  by_types <- simulate_exact(n_nodes, models$dyad_independent,
    c(-5, 0.5, 0, 0.1, 0.2, 0.3), node_attributes, "types",
    seed = 2
  )
  expect_identical(
    edgelist_digest(by_types), c(n_edges = 497, checksum = 16994617968)
  )
  step <- function(control, n_steps, seed, persistence = models$persistence,
                   coef_persistence = models$coef_persistence) {
    simulate_stergm(start, n_nodes, models$formation, persistence,
      models$coef_formation, coef_persistence, node_attributes, control,
      n_steps,
      seed = seed
    )
  }
  tergm_rule <- step(stergm_control(), 5, 4)
  expect_identical(
    edgelist_digest(tergm_rule), c(n_edges = 564, checksum = 23055285607)
  )
  expect_identical(
    attr(tergm_rule, "n_proposals"), c(4511L, 4043L, 4177L, 6205L, 5952L)
  )
  per_node <- step(stergm_control(per_node = 1 / 3), 4, 6)
  expect_identical(
    edgelist_digest(per_node), c(n_edges = 337, checksum = 7760097298)
  )
  expect_identical(attr(per_node, "n_proposals"), rep(100L, 4))
  separable <- step(stergm_control(per_node = 1.5, separable = TRUE), 4, 7)
  expect_identical(
    edgelist_digest(separable), c(n_edges = 472, checksum = 15804123373)
  )
  expect_identical(attr(separable, "n_proposals"), rep(450L, 4))
  formation_alone <- step(
    stergm_control(discordance_fraction = 0), 3, 9, NULL, NULL
  )
  expect_identical(
    edgelist_digest(formation_alone), c(n_edges = 65, checksum = 299407534)
  )
  expect_identical(
    attr(formation_alone, "n_proposals"), c(8360L, 5901L, 5768L)
  )
  # tergm's settings reach the crate each under its own name
  tergm_settings <- step(stergm_control(
    min_proposals = 2000, max_proposals = 5e4, p_value_threshold = 0.2,
    extra_proposals_factor = 1.5, discordance_fraction = 0.3
  ), 3, 5)
  expect_identical(
    edgelist_digest(tergm_settings), c(n_edges = 472, checksum = 14959064131)
  )
  expect_identical(
    attr(tergm_settings, "n_proposals"), c(6198L, 5077L, 6145L)
  )
  set.seed(12)
  from_r_seed <- simulate_stergm(start, n_nodes, models$formation,
    models$persistence, models$coef_formation, models$coef_persistence,
    node_attributes, stergm_control(),
    n_steps = 2
  )
  expect_identical(
    edgelist_digest(from_r_seed), c(n_edges = 407, checksum = 11530930216)
  )
  expect_identical(attr(from_r_seed, "n_proposals"), c(5739L, 4951L))
})

test_that("steps drawn exactly are the recorded ones", {
  nodes <- reference_nodes()
  n_nodes <- nodes$n_nodes
  node_attributes <- nodes$node_attributes
  models <- reference_models(node_attributes)
  coef_dyad_independent <- c(-5, 0.5, 0, 0.1, 0.2, 0.3)
  start <- simulate_exact(
    n_nodes, ergm_spec(~edges, node_attributes), -5, node_attributes,
    seed = 1
  )
  # the separable step of a dyad-independent formation model: no proposals
  separable <- simulate_stergm(start, n_nodes, models$dyad_independent,
    models$persistence, coef_dyad_independent, models$coef_persistence,
    node_attributes, stergm_control(separable = TRUE), 4,
    seed = 8
  )
  expect_identical(
    edgelist_digest(separable), c(n_edges = 2051, checksum = 297137450379)
  )
  expect_identical(attr(separable, "n_proposals"), rep(0L, 4))
  exact <- simulate_stergm(NULL, n_nodes, models$dyad_independent, NULL,
    coef_dyad_independent, NULL, node_attributes,
    stergm_control(exact = "types"), 2,
    seed = 10
  )
  expect_identical(
    edgelist_digest(exact), c(n_edges = 483, checksum = 16237505830)
  )
  expect_identical(attr(exact, "n_proposals"), c(0L, 0L))
})

test_that("a compiled model synced over steps draws the recorded steps", {
  nodes <- reference_nodes()
  node_attributes <- nodes$node_attributes
  models <- reference_models(node_attributes)
  coef_formation <- models$coef_formation
  edgelist <- simulate_exact(
    nodes$n_nodes, ergm_spec(~edges, node_attributes), -5, node_attributes,
    seed = 1
  )
  set.seed(13)
  model <- compile_stergm(
    edgelist, nodes$n_nodes, models$formation,
    models$persistence, coef_formation, models$coef_persistence,
    node_attributes, stergm_control()
  )
  ids <- seq_len(nodes$n_nodes)
  last_id <- nodes$n_nodes
  n_proposals <- integer()
  for (step in 1:8) {
    if (step %% 2 == 0) {
      departed <- sort(sample(length(ids), 4))
      kept <- !(edgelist[, 1] %in% departed | edgelist[, 2] %in% departed)
      shift <- function(v) v - findInterval(v, departed)
      edgelist <- cbind(shift(edgelist[kept, 1]), shift(edgelist[kept, 2]))
      arrivals <- list(
        race = sample(c("B", "H", "W"), 3, TRUE),
        deg = sample(0:3, 3, TRUE),
        age = round(runif(3, 18, 65), 2),
        risk = factor(sample(c("lo", "hi"), 3, TRUE))
      )
      node_attributes <- Map(function(x, y) {
        if (is.factor(x)) {
          factor(c(as.character(x[-departed]), as.character(y)), levels(x))
        } else {
          c(x[-departed], y)
        }
      }, node_attributes, arrivals[names(node_attributes)])
      ids <- c(ids[-departed], last_id + 1:3)
      last_id <- last_id + 3
    }
    changed <- sample(length(ids), 10)
    node_attributes$deg[changed] <- sample(0:3, 10, TRUE)
    compiled_sync(model, ids, node_attributes, edgelist)
    coef_formation[1] <- coef_formation[1] + 0.01 * (step %% 3 - 1)
    compiled_set_coefs(model, coef_formation, models$coef_persistence)
    if (step == 5) compiled_set_control(model, stergm_control(per_node = 2))
    edgelist <- compiled_step(model, seed = 100 + step)
    n_proposals <- c(n_proposals, attr(edgelist, "n_proposals"))
  }
  expect_identical(
    edgelist_digest(edgelist), c(n_edges = 602, checksum = 24215450683)
  )
  expect_identical(
    n_proposals, c(4481L, 4901L, 5049L, 5598L, 596L, 594L, 594L, 592L)
  )
})

test_that("a calibration finds the recorded flows", {
  model <- compile_stergm(NULL, 400, ergm_spec(~ edges + concurrent, list()),
    ergm_spec(~edges, list()), c(-8, -0.5), 2, list(),
    control = stergm_control(per_node = 8)
  )
  invisible(compiled_step(model, 40, seed = 1))
  calibration <- calibrate_proposals(model,
    replicates = 300, reference = 8,
    ladder = c(0.02, 0.5, 2, 4), margin = 0.1, seed = 2
  )
  expect_identical(calibration$threshold, 2)
  expect_identical(calibration$recommended_per_node, 4)
  expect_identical(calibration$candidates$passes, c(FALSE, FALSE, TRUE, TRUE))
  expect_equal(
    calibration$flows$mean,
    c(18.519999999999992, 11.163333333333329, 18.713333333333328),
    tolerance = 1e-14
  )
  expect_equal(
    calibration$flows$sd,
    c(4.1674322596529372, 3.6717290481323035, 3.9526235589650032),
    tolerance = 1e-14
  )
  separable_model <- compile_stergm(NULL, 400,
    ergm_spec(~ edges + concurrent, list()), ergm_spec(~edges, list()),
    c(-8, -0.5), 2, list(),
    control = stergm_control(per_node = 8, separable = TRUE)
  )
  invisible(compiled_step(separable_model, 40, seed = 3))
  separable <- calibrate_proposals(separable_model,
    replicates = 200, reference = 4, ladder = c(0.5, 1, 2), margin = 0.1,
    alpha = 0.1, safety = 1.5, seed = 4
  )
  expect_identical(separable$sampler, "separable")
  expect_identical(separable$threshold, 0.5)
  expect_identical(separable$recommended_per_node, 0.75)
  expect_identical(separable$candidates$passes, c(TRUE, TRUE, TRUE))
  expect_equal(
    separable$flows$mean,
    c(18.779999999999987, 11.190000000000005, 18.944999999999997),
    tolerance = 1e-14
  )
  expect_equal(
    separable$flows$sd,
    c(4.2451982925080856, 3.5350221936428818, 3.5588342905420141),
    tolerance = 1e-14
  )
})
