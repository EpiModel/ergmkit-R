## The shape of what the engine returns: one row per requested dyad, and exact
## counts

test_that("change_stats gives one row per dyad even without statistics", {
  spec <- parse_spec('{"ergmkit":1,"attributes":[],"terms":[]}')
  dyads <- cbind(c(1, 1), c(2, 3))
  without_terms <- change_stats(spec, list(), NULL, 3, dyads)
  expect_identical(dim(without_terms), c(2L, 0L))
  expect_identical(dim(change_stats(spec, list(), NULL, 3, NULL)), c(0L, 0L))
  expect_identical(
    dim(change_stats(spec, list(), NULL, 3, dyads[0, , drop = FALSE])),
    c(0L, 0L)
  )
})

test_that("change_stats keeps its shape with statistics", {
  spec <- ergm_spec(~ edges + concurrent, list())
  dyads <- cbind(c(1, 1, 2), c(2, 3, 3))
  with_terms <- change_stats(spec, list(), NULL, 3, dyads)
  expect_identical(dim(with_terms), c(3L, 2L))
  expect_identical(colnames(with_terms), c("edges", "concurrent"))
  expect_identical(dim(change_stats(spec, list(), NULL, 3, NULL)), c(0L, 2L))
  expect_identical(
    dim(change_stats(spec, list(), NULL, 3, dyads[0, , drop = FALSE])),
    c(0L, 2L)
  )
})

test_that("counts of a step and a summary are small integers", {
  model <- compile_stergm(
    NULL, 20, ergm_spec(~edges, list()), NULL, -3, NULL, list(),
    stergm_control(exact = "thinning")
  )
  expect_type(attr(compiled_step(model, 2, seed = 1), "n_proposals"), "integer")
  model_summary <- summary(model)
  expect_type(model_summary$n_nodes, "integer")
  expect_type(model_summary$n_edges, "integer")
})

test_that("a summary prints counts above the integer range whole", {
  for (n_edges in c("2147483647", "2147483648", "4294967295")) {
    model_summary <- structure(
      list(
        n_nodes = 100000L, n_edges = as.numeric(n_edges),
        n_types_formation = 0L,
        n_types_persistence = 0L, sampler = "chain", stopping_rule = "tergm",
        per_node = NA_real_, discordance_fraction = 0.5
      ),
      class = "summary.ergmkit_compiled"
    )
    expect_output(
      print(model_summary), paste0(" 100000 nodes, ", n_edges, " edges"),
      fixed = TRUE
    )
  }
})
