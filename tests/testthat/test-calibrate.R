## Calibrating the number of proposals per node: too few fall short of the
## reference, the reference's dissolutions match their exact expectation, the
## model is left as it was, and the recommendation is a control.
test_that("calibration finds the proposals a step needs", {
  n_nodes <- 400
  formation <- ergm_spec(~ edges + concurrent, list())
  persistence <- ergm_spec(~edges, list())
  model <- compile_stergm(NULL, n_nodes, formation, persistence, c(-8, -0.5), 2,
    list(),
    control = stergm_control(per_node = 8)
  )
  edgelist <- compiled_step(model, 40, seed = 1)
  calibration <- calibrate_proposals(model,
    replicates = 800, reference = 8,
    ladder = c(0.02, 0.5, 2, 4), margin = 0.1, seed = 2
  )
  expect_identical(summary(model)$n_edges, nrow(edgelist))
  expect_identical(
    calibration$flows$name,
    c("formation: edges", "formation: concurrent", "dissolution: edges")
  )
  expect_true(all(calibration$flows$tested))
  dissolutions <- calibration$flows[3, ]
  expect_lt(
    abs(dissolutions$mean - nrow(edgelist) / (1 + exp(2))),
    4 * dissolutions$sd / sqrt(800)
  )
  expect_false(calibration$candidates$passes[1])
  expect_gte(calibration$threshold, 0.5)
  expect_identical(
    calibration$recommended_per_node, 2 * calibration$threshold
  )
  expect_identical(nrow(calibration$comparisons), 4L * 3L)
  expect_output(print(calibration), "proposals per node")
  expect_identical(calibration$sampler, "chain")
  expect_output(print(calibration), "for tergm's chain")
  compiled_set_control(
    model, stergm_control(per_node = calibration$recommended_per_node)
  )
  expect_identical(
    attr(compiled_step(model, seed = 3), "n_proposals"),
    as.integer(round(calibration$recommended_per_node * n_nodes))
  )
  # an exact draw makes no proposals; settings out of range
  exact <- compile_stergm(NULL, n_nodes, persistence, NULL, -6, NULL, list(),
    control = stergm_control(exact = "thinning")
  )
  expect_error(
    calibrate_proposals(exact, replicates = 2, reference = 16),
    "no proposals",
    class = "ergmkit_error"
  )
  expect_error(
    calibrate_proposals(model,
      replicates = 2, reference = 16, ladder = c(1, 0.5)
    ),
    "increasing",
    class = "ergmkit_error"
  )
  expect_error(
    calibrate_proposals(model, replicates = 2.5, reference = 16),
    "calibration: invalid type",
    class = "ergmkit_error"
  )
  expect_error(
    calibrate_proposals(model, replicates = 10, reference = 4, margin = NULL),
    "`margin` must be one finite number",
    class = "ergmkit_error"
  )
  expect_error(
    calibrate_proposals(model, replicates = NA, reference = 4),
    "`replicates` must be one finite number",
    class = "ergmkit_error"
  )
  expect_error(
    calibrate_proposals(model, replicates = 10, reference = 4, ladder = NA),
    "`ladder` must be finite numbers",
    class = "ergmkit_error"
  )
  expect_error(
    compiled_set_control(model, unclass(stergm_control(per_node = 1))),
    "must come from stergm_control",
    class = "ergmkit_error"
  )
})

test_that("the cost of a calibration has no default", {
  model <- compile_stergm(NULL, 50, ergm_spec(~edges, list()), NULL, -3, NULL,
    list(),
    control = stergm_control(per_node = 1)
  )
  expect_error(calibrate_proposals(model, reference = 16), "replicates")
  expect_error(calibrate_proposals(model, replicates = 100), "reference")
})
