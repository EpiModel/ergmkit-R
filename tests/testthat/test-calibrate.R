## Calibrating the number of proposals per node: too few fall short of the reference, the reference's
## dissolutions match their exact expectation, the model is left as it was, and the recommendation is a
## control.
test_that("calibration finds the proposals a step needs", {
  n <- 400
  formation <- ergm_spec(~ edges + concurrent, list())
  persistence <- ergm_spec(~ edges, list())
  model <- compile_stergm(NULL, n, formation, persistence, c(-8, -0.5), 2, list(),
                          control = stergm_control(per_node = 8))
  el <- compiled_step(model, 40, seed = 1)
  cal <- calibrate_proposals(model, ladder = c(0.02, 0.5, 2, 4), reference = 8, replicates = 800, margin = 0.1,
                             seed = 2)
  expect_identical(compiled_info(model)$n_edges, nrow(el))
  expect_identical(cal$flows$name, c("formation: edges", "formation: concurrent", "dissolution: edges"))
  expect_true(all(cal$flows$tested))
  d <- cal$flows[3, ]
  expect_lt(abs(d$mean - nrow(el) / (1 + exp(2))), 4 * d$sd / sqrt(800))
  expect_false(cal$candidates$passes[1])
  expect_gte(cal$threshold, 0.5)
  expect_identical(cal$per_node, 2 * cal$threshold)
  expect_identical(nrow(cal$rungs), 4L * 3L)
  expect_output(print(cal), "proposals per node")
  expect_identical(cal$mode, "chain")
  expect_output(print(cal), "for tergm's chain")
  compiled_set_control(model, stergm_control(per_node = cal$per_node))
  expect_identical(attr(compiled_step(model, seed = 3), "n_mh"), as.integer(round(cal$per_node * n)))
  # an exact draw makes no proposals; settings out of range
  exact <- compile_stergm(NULL, n, persistence, NULL, -6, NULL, list(),
                          control = stergm_control(exact = "thinning"))
  expect_error(calibrate_proposals(exact, replicates = 2), "no proposals")
  expect_error(calibrate_proposals(model, ladder = c(1, 0.5)), "increasing")
  expect_error(compiled_set_control(model, unclass(stergm_control(per_node = 1))), "must come from stergm_control")
})
