## A compiled STERGM kept from step to step runs the chains of simulate_stergm()
## with the same inputs and seeds, while coefficients, attributes, departures
## and arrivals change.
test_that("compiled steps are the stateless steps", {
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

test_that("compiled models refuse what they fix", {
  attrs <- list(race = rep(c("B", "W"), 25))
  form <- ergm_spec(~ edges + nodematch("race"), attrs)
  model <- compile_stergm(NULL, 50, form, NULL, c(-3, -Inf), NULL, attrs, stergm_control(discordance_fraction = 0))
  expect_error(compiled_set_coefs(model, c(-3, 1)), "structural zeros")
  expect_error(compiled_set_attr(model, "sex", 1), "not read by the model")
  expect_error(compiled_set_attr(model, "race", "Q", 1), "outside its levels")
})
