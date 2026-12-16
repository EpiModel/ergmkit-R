example_attributes <- list(
  age.grp = 1:5,
  race = c("B", "H", "W", "B", "H"),
  role.class = c("I", "R", "V", "I", "R"),
  age = c(18, 25, 33, 47, 64)
)

test_that("the example JSON spec is the spec of its formula", {
  path <- system.file("extdata", "spec-example.json", package = "ergmkit")
  expect_true(file.exists(path))
  spec <- read_spec(path)
  from_formula <- ergm_spec(
    ~ edges + nodematch("age.grp", diff = TRUE) + nodefactor("race") +
      nodematch("race", levels = c("B", "H")) + nodemix("role.class") +
      nodecov("age") + absdiff("age", pow = 0.5) + concurrent +
      degrange(from = 3) + isolates,
    example_attributes,
    constraints = ~ blocks("role.class", levels2 = c(1, 3))
  )
  as_list <- function(json) jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(as_list(spec$json), as_list(from_formula$json))
  expect_identical(spec$names, from_formula$names)
  expect_length(spec$names, 21)
})

test_that("a simulation from the example spec runs", {
  spec <- read_spec(
    system.file("extdata", "spec-example.json", package = "ergmkit")
  )
  set.seed(1)
  n_nodes <- 500
  node_attributes <- list(
    age.grp = sample(1:5, n_nodes, TRUE),
    race = sample(c("B", "H", "W"), n_nodes, TRUE),
    role.class = sample(c("I", "R", "V"), n_nodes, TRUE),
    age = runif(n_nodes, 18, 65)
  )
  coef_formation <- spec_coefs(spec, c(
    edges = -9, nodematch.race = 0.5, absdiff0.5.age = -0.4,
    concurrent = -1, `deg3+` = -Inf
  ))
  persistence <- ergm_spec(~edges, node_attributes)
  edgelist <- NULL
  for (week in 1:52) {
    edgelist <- simulate_stergm(edgelist, n_nodes, spec, persistence,
      coef_formation,
      coef_persistence = log(19), node_attributes = node_attributes
    )
  }
  expect_gt(nrow(edgelist), 0)
  degree <- tabulate(c(edgelist), n_nodes)
  expect_lte(max(degree), 2)
  # no edge within the blocked role pairs (I-I, R-R)
  roles <- matrix(node_attributes$role.class[edgelist], ncol = 2)
  expect_false(any(roles[, 1] == roles[, 2] & roles[, 1] %in% c("I", "R")))
})

test_that("the installed example is a copy of the crate's reference example", {
  manifest <- test_path("..", "..", "src", "rust", "Cargo.toml")
  skip_if_not(
    file.exists(manifest),
    "the package's sources are not here (tests run from a built package)"
  )
  skip_if_not(nzchar(Sys.which("cargo")), "cargo is not on the PATH")
  # the crate's sources that cargo fetched, at the version of Cargo.lock
  metadata <- suppressWarnings(system2(
    "cargo",
    c(
      "metadata", "--format-version", "1", "--locked", "--offline",
      "--manifest-path", shQuote(manifest)
    ),
    stdout = TRUE, stderr = FALSE
  ))
  skip_if(!is.null(attr(metadata, "status")), "offline cargo metadata failed")
  packages <- jsonlite::fromJSON(
    paste(metadata, collapse = "\n"),
    simplifyVector = FALSE
  )$packages
  crate <- Filter(function(package) package$name == "ergmkit", packages)[[1]]
  example <- file.path(
    dirname(crate$manifest_path), "examples", "spec-example.json"
  )
  installed <- system.file("extdata", "spec-example.json", package = "ergmkit")
  expect_identical(readLines(installed), readLines(example))
})
