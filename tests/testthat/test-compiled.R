## A compiled STERGM kept from step to step runs the chains of simulate_stergm()
## (a model compiled for one call) with the same inputs and seeds, while coefficients, attributes, departures
## and arrivals change.
test_that("a kept model steps as one-call simulations do", {
  set.seed(1)
  n <- 400
  attrs <- list(race = sample(c("B", "H", "W"), n, TRUE), deg = sample(0:3, n, TRUE), age = runif(n, 18, 65))
  form <- ergm_spec(~ edges + nodematch("race") + nodefactor("deg") + absdiff("age") + concurrent, attrs)
  pers <- ergm_spec(~ edges + nodematch("race"), attrs)
  coef_form <- c(-7, 0.6, 0, 0.1, 0.2, 0.3, -0.03, -0.5)
  coef_pers <- c(3, 0.4)
  el <- simulate_exact(n, ergm_spec(~edges, attrs), -5, attrs, seed = 1)
  model <- compile_stergm(el, n, form, pers, coef_form, coef_pers, attrs)
  expect_output(print(model), "400 nodes")
  for (t in 1:12) {
    if (t %% 3 == 0) {
      # departures and arrivals, and the network without the departed nodes
      deleted <- sort(sample(n, 5))
      keep <- !(el[, 1] %in% deleted | el[, 2] %in% deleted)
      shift <- function(v) v - findInterval(v, deleted)
      el <- cbind(shift(el[keep, 1]), shift(el[keep, 2]))
      new <- list(race = sample(c("B", "H", "W"), 6, TRUE), deg = sample(0:3, 6, TRUE), age = runif(6, 18, 65))
      attrs <- Map(function(x, y) c(x[-deleted], y), attrs, new[names(attrs)])
      n <- n - 5 + 6
      compiled_rebuild(model, deleted, new, el, n)
    } else {
      compiled_rebuild(model, integer(), lapply(attrs, `[`, 0), el, n)
    }
    changed <- sample(n, 20)
    attrs$deg[changed] <- sample(0:3, 20, TRUE)
    compiled_set_attr(model, "deg", attrs$deg[changed], changed)
    if (t == 7) {
      attrs$age <- attrs$age + 0.1
      compiled_set_attr(model, "age", attrs$age)
    }
    coef_form[1] <- coef_form[1] + 0.01 * (t %% 3 - 1)
    compiled_set_coefs(model, coef_form, coef_pers)
    a <- simulate_stergm(el, n, form, pers, coef_form, coef_pers, attrs, seed = 100 + t)
    b <- compiled_step(model, seed = 100 + t)
    expect_identical(b, a, label = paste("step", t))
    el <- a
  }
  expect_gt(nrow(el), 20)
})

## The same through compiled_sync(): ids, raw attributes (strings, integers,
## numbers) and the network, departures anywhere and arrivals last.
test_that("a synced model steps as one-call simulations do", {
  set.seed(2)
  n <- 300
  attrs <- list(race = sample(c("B", "H", "W"), n, TRUE), deg = sample(0:3, n, TRUE), age = runif(n, 18, 65))
  form <- ergm_spec(~ edges + nodematch("race") + nodefactor("deg") + absdiff("age") + concurrent, attrs)
  pers <- ergm_spec(~ edges + nodematch("deg"), attrs)
  coef_form <- c(-6.5, 0.6, 0, 0.1, 0.2, 0.3, -0.03, -0.5)
  coef_pers <- c(3, 0.4)
  ids <- 1:n
  last <- n
  el <- simulate_exact(n, ergm_spec(~edges, attrs), -5, attrs, seed = 2)
  model <- compile_stergm(el, n, form, pers, coef_form, coef_pers, attrs, ids = ids)
  for (t in 1:10) {
    if (t %% 2 == 0) {
      gone <- sort(sample(n, 4))
      keep <- !(el[, 1] %in% gone | el[, 2] %in% gone)
      shift <- function(v) v - findInterval(v, gone)
      el <- cbind(shift(el[keep, 1]), shift(el[keep, 2]))
      new <- list(race = sample(c("B", "H", "W"), 3, TRUE), deg = sample(0:3, 3, TRUE), age = runif(3, 18, 65))
      attrs <- Map(function(x, y) c(x[-gone], y), attrs, new[names(attrs)])
      ids <- c(ids[-gone], last + 1:3)
      last <- last + 3
      n <- n - 4 + 3
    }
    changed <- sample(n, 15)
    attrs$deg[changed] <- sample(0:3, 15, TRUE)
    if (t == 5) attrs$age <- attrs$age + 0.1
    compiled_sync(model, if (t %% 3 == 0) as.numeric(ids) else ids, attrs, el)
    compiled_set_coefs(model, coef_form, coef_pers)
    a <- simulate_stergm(el, n, form, pers, coef_form, coef_pers, attrs, seed = 200 + t)
    b <- compiled_step(model, seed = 200 + t)
    expect_identical(b, a, label = paste("step", t))
    el <- a
  }
  # any order is right: the nodes reversed, the network with them
  rev_el <- cbind(n + 1L - el[, 2], n + 1L - el[, 1])
  rev_attrs <- lapply(attrs, rev)
  compiled_sync(model, rev(ids), rev_attrs, rev_el)
  expect_identical(compiled_step(model, seed = 9),
                   simulate_stergm(rev_el, n, form, pers, coef_form, coef_pers, rev_attrs, seed = 9))
  expect_error(compiled_sync(model, ids, list(race = attrs$race), el), "no attribute `age`|no attribute `deg`")
  attrs$race[3] <- "Q"
  expect_error(compiled_sync(model, ids, attrs, el), 'node 3 has the value "Q", not one of the levels')
})

test_that("compiled models refuse what they fix", {
  attrs <- list(race = rep(c("B", "W"), 25))
  form <- ergm_spec(~ edges + nodematch("race"), attrs)
  model <- compile_stergm(NULL, 50, form, NULL, c(-3, -Inf), NULL, attrs, stergm_control(discordance_fraction = 0))
  expect_error(compiled_set_coefs(model, c(-3, 1)), "structural zeros")
  expect_error(compiled_set_attr(model, "sex", 1), "not read by the model")
  expect_error(compiled_set_attr(model, "race", "Q", 1), 'the value "Q", not one of the levels')
})

test_that("the sampler is fixed at compilation, and shown", {
  attrs <- list(race = rep(c("B", "W"), 25))
  form <- ergm_spec(~ edges + nodematch("race"), attrs)
  pers <- ergm_spec(~ edges, attrs)
  model <- compile_stergm(NULL, 50, form, pers, c(-3, 0.5), 2, attrs,
                          stergm_control(separable = TRUE, per_node = 1))
  info <- compiled_info(model)
  expect_identical(info[c("mode", "stop", "per_node")], list(mode = "separable", stop = "per_node", per_node = 1))
  expect_output(print(model), "the separable step, 1 proposals per node")
  # proposals can change; the sampler cannot: no silent switch to tergm's chain
  compiled_set_control(model, stergm_control(separable = TRUE, per_node = 2))
  expect_identical(compiled_info(model)$per_node, 2)
  expect_error(compiled_set_control(model, stergm_control(per_node = 2)), "fixed when the model is compiled")
  expect_identical(compiled_info(model)$mode, "separable")
  chain <- compile_stergm(NULL, 50, form, pers, c(-3, 0.5), 2, attrs)
  expect_identical(compiled_info(chain)[c("mode", "stop")], list(mode = "chain", stop = "tergm"))
  expect_true(is.na(compiled_info(chain)$per_node))
  expect_output(print(chain), "tergm's chain, tergm's adaptive rule")
})

## A draw whose rate of candidates overflows (coefficients too large for the
## nodes) is an ergmkit_error naming the step, and leaves the network as it was
test_that("an overflowing exact draw is an error that keeps the network", {
  attrs <- list()
  model <- compile_stergm(NULL, 50, ergm_spec(~edges, attrs), NULL, -3, attrs = attrs,
                          control = stergm_control(exact = "thinning"))
  before <- compiled_step(model, seed = 1)
  expect_gt(nrow(before), 0)
  compiled_set_coefs(model, 800)
  expect_error(compiled_step(model, nsteps = 2, seed = 2), "step 1 of 2: .*overflows", class = "ergmkit_error")
  expect_identical(compiled_info(model)$n_edges, nrow(before))
})
