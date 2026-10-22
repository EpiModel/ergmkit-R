example_attrs <- list(age.grp = 1:5, race = c("B", "H", "W", "B", "H"), role.class = c("I", "R", "V", "I", "R"),
                      age = c(18, 25, 33, 47, 64))

test_that("the example JSON spec is the spec of its formula", {
  path <- system.file("extdata", "spec-example.json", package = "ergmkit")
  expect_true(file.exists(path))
  spec <- read_spec(path)
  from_formula <- ergm_spec(
    ~ edges + nodematch("age.grp", diff = TRUE) + nodefactor("race") + nodematch("race", levels = c("B", "H")) +
      nodemix("role.class") + nodecov("age") + absdiff("age", pow = 0.5) + concurrent + degrange(from = 3) +
      isolates,
    example_attrs, constraints = ~blocks("role.class", levels2 = c(1, 3)))
  parse <- function(json) jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(parse(spec$json), parse(from_formula$json))
  expect_identical(spec$names, from_formula$names)
  expect_length(spec$names, 21)
})

test_that("the README's simulation from the example spec runs", {
  spec <- read_spec(system.file("extdata", "spec-example.json", package = "ergmkit"))
  set.seed(1)
  n <- 500
  attrs <- list(age.grp = sample(1:5, n, TRUE), race = sample(c("B", "H", "W"), n, TRUE),
                role.class = sample(c("I", "R", "V"), n, TRUE), age = runif(n, 18, 65))
  coef <- spec_coefs(spec, c(edges = -9, nodematch.race = 0.5, absdiff0.5.age = -0.4, concurrent = -1,
                             `deg3+` = -Inf))
  pers <- ergm_spec(~edges, attrs)
  el <- NULL
  for (week in 1:52) el <- simulate_stergm(el, n, spec, pers, coef, coef_pers = log(19), attrs = attrs)
  expect_gt(nrow(el), 0)
  degree <- tabulate(c(el), n)
  expect_lte(max(degree), 2)
  # no edge within the blocked role pairs (I-I, R-R)
  roles <- matrix(attrs$role.class[el], ncol = 2)
  expect_false(any(roles[, 1] == roles[, 2] & roles[, 1] %in% c("I", "R")))
})

test_that("the installed example is a copy of the crate's reference example", {
  crate <- test_path("..", "..", "src", "rust", "ergmkit", "examples", "spec-example.json")
  skip_if_not(file.exists(crate), "the crate's sources are not here (tests run from a built package)")
  installed <- system.file("extdata", "spec-example.json", package = "ergmkit")
  expect_identical(readLines(installed), readLines(crate))
})
