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

## A separable step reports its dissolutions but never tests them: the report
## and its print say so, and the decision rests on the formation flows.
test_that("a separable calibration does not test the shared dissolutions", {
  model <- compile_stergm(
    NULL, 400, ergm_spec(~ edges + concurrent, list()),
    ergm_spec(~edges, list()), c(-8, -0.5), 2, list(),
    control = stergm_control(per_node = 4, separable = TRUE)
  )
  invisible(compiled_step(model, 40, seed = 1))
  calibration <- calibrate_proposals(model,
    replicates = 800, reference = 4, ladder = c(0.5, 2), margin = 0.1,
    seed = 2
  )
  flows <- calibration$flows
  expect_identical(
    flows$tested[flows$name == "dissolution: edges"], FALSE
  )
  expect_lte(flows$needed[flows$name == "dissolution: edges"], 800)
  expect_true(all(flows$tested[grepl("^formation", flows$name)]))
  expect_false(is.na(calibration$recommended_per_node))
  expect_output(print(calibration), "dissolution: edges \\(shared with")
})

## A report as calibrate_proposals() returns it, for its print
calibration_report <- function(sampler, flows) {
  structure(
    list(
      recommended_per_node = NA_real_, sampler = sampler,
      threshold = NA_real_,
      candidates = data.frame(per_node = 1, passes = FALSE),
      flows = flows,
      comparisons = data.frame(
        per_node = 1, flow = flows$name, mean = 1, lower = -1, upper = 1,
        equivalent = TRUE
      ),
      settings = list(
        replicates = 500, reference = 4, margin = 0.1, alpha = 0.05,
        safety = 2
      )
    ),
    class = "ergmkit_calibration"
  )
}

test_that("a calibration of no tested flow prints no recommendation", {
  calibration <- calibration_report("separable", data.frame(
    name = c("formation: edges", "dissolution: edges"),
    mean = c(20, 17), sd = c(4, 4), tested = FALSE, needed = c(900, 300)
  ))
  expect_output(print(calibration), "no recommendation, no flow is tested")
  expect_output(print(calibration), "formation: edges \\(needs 900 replicates")
  expect_output(print(calibration), "dissolution: edges \\(shared with")
})

test_that("a separable step's dissolutions print as shared, never as noisy", {
  flows <- data.frame(
    name = c(
      "formation: edges", "formation: concurrent", "dissolution: edges",
      "dissolution: nodematch.race"
    ),
    mean = c(20, 0, 17, 0), sd = c(4, 0, 4, 0), tested = FALSE,
    needed = c(900, NA, 9000, NA)
  )
  separable <- capture.output(print(calibration_report("separable", flows)))
  expect_true(any(separable == "  formation: edges (needs 900 replicates)"))
  expect_true(any(separable == "  formation: concurrent (mean 0)"))
  expect_true(any(separable == paste(
    "  dissolution: edges (shared with the reference, never tested)"
  )))
  expect_true(any(separable == paste(
    "  dissolution: nodematch.race (shared with the reference, never tested)"
  )))
  chain <- capture.output(print(calibration_report("chain", flows)))
  expect_true(any(chain == "  dissolution: edges (needs 9,000 replicates)"))
  expect_true(any(chain == "  dissolution: nodematch.race (mean 0)"))
})

test_that("a shared dissolution too noisy to resolve prints as shared", {
  model <- compile_stergm(
    t(utils::combn(16, 2)), 16, ergm_spec(~concurrent, list()),
    ergm_spec(~edges, list()), 0, 2, list(),
    control = stergm_control(per_node = 1, separable = TRUE)
  )
  calibration <- calibrate_proposals(model,
    replicates = 4, reference = 16, ladder = c(0.25, 1), margin = 0.1,
    seed = 6
  )
  flows <- calibration$flows
  dissolution <- flows[flows$name == "dissolution: edges", ]
  expect_false(dissolution$tested)
  expect_gt(dissolution$needed, 4)
  expect_output(
    print(calibration),
    "dissolution: edges (shared with the reference, never tested)",
    fixed = TRUE
  )
})
