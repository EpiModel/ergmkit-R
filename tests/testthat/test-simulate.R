test_that("exact draws are on target, by thinning and by types", {
  x <- test_network(n = 200)
  spec <- ergm_spec(~ edges + nodefactor("race") + nodematch("grp"), x$attrs)
  coef <- c(-5, 0, 0.4, 0.8, 1)
  # the expected number of edges, summed over dyads
  pairs <- t(combn(x$n, 2))
  code <- match(x$attrs$race, c("B", "H", "W"))
  eta <- coef[1] + c(0, 0.4, 0.8)[code[pairs[, 1]]] + c(0, 0.4, 0.8)[code[pairs[, 2]]] +
    coef[5] * (x$attrs$grp[pairs[, 1]] == x$attrs$grp[pairs[, 2]])
  p <- stats::plogis(eta)
  for (method in c("thinning", "types")) {
    set.seed(1)
    edges <- replicate(300, nrow(simulate_exact(x$n, spec, coef, x$attrs, method)))
    z <- (mean(edges) - sum(p)) / sqrt(sum(p * (1 - p)) / length(edges))
    expect_lt(abs(z), 4, label = method)
  }
  el <- simulate_exact(x$n, spec, coef, x$attrs, seed = 5)
  expect_true(all(el[, 1] < el[, 2]))
  expect_false(is.unsorted(el[, 1] * 1e6 + el[, 2]))
})

test_that("numeric attributes need thinning; blocks are never edges", {
  x <- test_network(n = 200)
  spec <- ergm_spec(~ edges + absdiff("age"), x$attrs)
  expect_gt(nrow(simulate_exact(x$n, spec, c(-3, -0.02), x$attrs)), 0)
  expect_error(simulate_exact(x$n, spec, c(-3, -0.02), x$attrs, "types"), "categorical")
  blocked <- ergm_spec(~edges, x$attrs, ~blocks("race", levels2 = TRUE))
  # every pair of levels blocked: no edge at all
  expect_identical(nrow(simulate_exact(x$n, blocked, -1, x$attrs)), 0L)
  within <- ergm_spec(~edges, x$attrs, ~blocks("race", levels2 = c(1, 3, 6)))
  el <- simulate_exact(x$n, within, -2, x$attrs)
  expect_gt(nrow(el), 0)
  expect_true(all(x$attrs$race[el[, 1]] != x$attrs$race[el[, 2]]))
})

test_that("STERGM steps are reproducible and on scale", {
  x <- test_network(n = 500, n_edges = 0)
  form <- ergm_spec(~ edges + nodematch("race") + concurrent, x$attrs)
  pers <- ergm_spec(~edges, x$attrs)
  # formation for mean degree about 0.8 at duration 20 (edges dissolve at 1/20)
  coef_form <- c(log(200 / 20 / choose(500, 2)), 0.5, -0.5)
  run <- function(seed) {
    el <- NULL
    for (t in 1:150) el <- simulate_stergm(el, x$n, form, pers, coef_form, log(19), x$attrs, seed = seed + t)
    el
  }
  a <- run(10)
  expect_identical(a, run(10))
  expect_gt(nrow(a), 100)
  expect_lt(nrow(a), 400)
  set.seed(3)
  b <- simulate_stergm(a, x$n, form, pers, coef_form, log(19), x$attrs, nsteps = 3)
  set.seed(3)
  expect_identical(simulate_stergm(a, x$n, form, pers, coef_form, log(19), x$attrs, nsteps = 3), b)
  expect_length(attr(b, "n_mh"), 3)
  expect_true(all(attr(b, "n_mh") >= 1000))
  # formation alone, from the current network (EpiModel's duration-1 networks)
  one <- simulate_stergm(a, x$n, form, NULL, coef_form, NULL, x$attrs, stergm_control(discordance_fraction = 0))
  expect_true(is.matrix(one))
})

test_that("inputs are checked by the engine", {
  x <- test_network(n = 50, n_edges = 0)
  form <- ergm_spec(~ edges + nodefactor("race"), x$attrs)
  expect_error(simulate_stergm(NULL, x$n, form, NULL, c(-3, 0), NULL, x$attrs), "coefficients")
  expect_error(simulate_stergm(cbind(1, 1), x$n, form, NULL, c(-3, 0, 0, 0), NULL, x$attrs), "edge 1")
  expect_error(simulate_stergm(rbind(c(1, 2), c(2, 1)), x$n, form, NULL, c(-3, 0, 0, 0), NULL, x$attrs), "twice")
  bad <- x$attrs
  bad$race[3] <- "Q"
  expect_error(simulate_stergm(NULL, x$n, form, NULL, c(-3, 0, 0, 0), NULL, bad), 'value "Q", not one of the levels')
})

test_that("tergm controls convert", {
  ctl <- list(MCMC.burnin.min = 2000, MCMC.burnin.max = 5e4, MCMC.burnin.pval = 0.2, MCMC.burnin.add = 1,
              MCMC.prop.args = list(discordance_fraction = 0.3))
  x <- unclass(as_stergm_control(ctl))
  expect_identical(x[c("min_proposals", "max_proposals", "pval", "add", "discordance_fraction")],
                   list(min_proposals = 2000, max_proposals = 5e4, pval = 0.2, add = 1, discordance_fraction = 0.3))
  expect_null(x$per_node)
  expect_false(x$separable)
  expect_identical(as_stergm_control(ctl, 0)$discordance_fraction, 0)
  x <- as_stergm_control(ctl, 0, per_node = 2, separable = TRUE)
  expect_identical(c(x$per_node, x$separable), c(2, TRUE))
  # named, and said in words
  expect_identical(stergm_control(exact = "types")$exact, "types")
  expect_output(print(stergm_control(exact = "types")), "an exact draw by types")
  expect_output(print(x), "the separable step, 2 proposals per node")
  expect_output(print(stergm_control()), "tergm's chain, tergm's adaptive rule")
  expect_error(stergm_control(separable = TRUE, exact = "types"), "not both")
})

test_that("controls never drop or replace a setting silently", {
  # a calibration that found no number gives NA: an error, not tergm's rule
  expect_error(stergm_control(per_node = NA), "calibration that found no number")
  expect_error(stergm_control(per_node = -1), "positive number")
  expect_error(stergm_control(per_node = c(1, 2)), "one positive number")
  expect_error(stergm_control(exact = "thinning", per_node = 1), "without `per_node`")
  expect_error(as_stergm_control(list(MCMC.burnin.min = 1000)), "not a tergm control list")
  # the engine refuses the same in a control vector built by hand
  x <- test_network(n = 50, n_edges = 0)
  form <- ergm_spec(~ edges, x$attrs)
  ctl <- stergm_control()
  ctl$per_node <- NA
  expect_error(compile_stergm(NULL, x$n, form, NULL, -3, NULL, x$attrs, ctl), "positive number")
  ctl <- stergm_control()
  ctl$per_nod <- 2
  expect_error(compile_stergm(NULL, x$n, form, NULL, -3, NULL, x$attrs, ctl), "unused argument")
  expect_error(compile_stergm(NULL, x$n, form, NULL, -3, NULL, x$attrs, c(1000, 1e5, 0.5, 1, 0.5, 0, 0)),
               "must come from stergm_control")
})

test_that("seeds are u32 only, and errors come back as R conditions", {
  x <- test_network(n = 50, n_edges = 0)
  form <- ergm_spec(~ edges, x$attrs)
  model <- compile_stergm(NULL, x$n, form, NULL, -3, NULL, x$attrs, stergm_control(exact = "thinning"))
  expect_identical(compiled_step(model, seed = 2^32 - 1), compiled_step(model, seed = 2^32 - 1))
  for (bad in list(2^32, -1, 1.5, NA, c(1, 2))) expect_error(compiled_step(model, seed = bad), "a u32")
  # an engine error is an `ergmkit_error` condition raised in R, not a panic
  expect_error(compiled_set_coefs(model, c(-3, 1)), class = "ergmkit_error")
  expect_error(compiled_set_coefs(model, c(-3, 1)), "coefficients")
})

## Raw attributes are coded on the Rust side as match() would: the same chain
## whatever the vectors' type, and an error naming the node for a value
## outside the levels.
test_that("attributes are coded the same whatever their type", {
  set.seed(5)
  n <- 300
  attrs <- list(race = sample(c("B", "H", "W"), n, TRUE), deg = sample(0:3, n, TRUE), hiv = sample(c(TRUE, FALSE), n, TRUE))
  form <- ergm_spec(~ edges + nodematch("race") + nodefactor("deg") + nodefactor("hiv"), attrs)
  coef <- c(-5, rep(0.2, length(form$names) - 1))
  run <- function(a) simulate_stergm(NULL, n, form, NULL, coef, NULL, a, stergm_control(discordance_fraction = 0),
                                     nsteps = 3, seed = 2)
  ref <- run(attrs)
  expect_gt(nrow(ref), 10)
  expect_identical(run(modifyList(attrs, list(race = factor(attrs$race, levels = c("W", "H", "B"))))), ref)
  expect_identical(run(modifyList(attrs, list(deg = as.numeric(attrs$deg)))), ref)
  expect_identical(run(modifyList(attrs, list(hiv = as.integer(attrs$hiv)))), ref)
  bad <- attrs
  bad$deg[7] <- 9L
  expect_error(run(bad), "attribute `deg`: node 7 has the value 9, not one of the levels")
  expect_error(run(attrs[c("race", "hiv")]), "attribute `deg` is missing")
})

## Proposals per node, and the separable step: its persistence model must be
## dyad-independent; a kept model steps it as the one-call simulation does.
test_that("per-node proposals and the separable step", {
  set.seed(6)
  n <- 400
  attrs <- list(race = sample(c("B", "H", "W"), n, TRUE))
  form <- ergm_spec(~ edges + nodematch("race") + concurrent, attrs)
  pers <- ergm_spec(~ edges + nodematch("race"), attrs)
  coef_form <- c(-6, 0.5, -0.5)
  coef_pers <- c(3, 0.3)
  el <- simulate_exact(n, ergm_spec(~edges, attrs), -5.5, attrs, seed = 1)
  out <- simulate_stergm(el, n, form, pers, coef_form, coef_pers, attrs, stergm_control(per_node = 2), seed = 3)
  expect_identical(attr(out, "n_mh"), 800L)
  ctl <- stergm_control(per_node = 1, separable = TRUE)
  a <- simulate_stergm(el, n, form, pers, coef_form, coef_pers, attrs, ctl, nsteps = 4, seed = 4)
  expect_identical(attr(a, "n_mh"), rep(400L, 4))
  expect_gt(nrow(a), nrow(el) / 2)
  model <- compile_stergm(el, n, form, pers, coef_form, coef_pers, attrs, ctl)
  expect_identical(compiled_step(model, 4, seed = 4), a)
  deg <- ergm_spec(~ edges + concurrent, attrs)
  expect_error(simulate_stergm(el, n, form, deg, coef_form, c(3, -1), attrs, ctl, seed = 1),
               "dyad-independent persistence")
})
