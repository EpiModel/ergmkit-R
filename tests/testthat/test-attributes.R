## Attributes: their coding through a saved spec, at the edges of the dense
## lookup, by the kind of term that reads them, and by name

one_dyad <- matrix(1:2, nrow = 1)

saved <- function(spec) parse_spec(spec_json(spec))

test_that("categories match the same values before and after saving", {
  for (values in list(
    c(0.1, 0.2), c(FALSE, TRUE), rep(100000, 2), c(1e-4, 3e5),
    c(-2.5, 1e20), c(1 / 3, 2 / 3), c(0.1 + 0.2, 0.7), c(-2^63, 2^63),
    c("1", "1.0"), factor(c("x", "1e+05"))
  )) {
    node_attributes <- list(g = values)
    label <- deparse1(values)
    spec <- ergm_spec(~ nodefactor("g") + nodemix("g"), node_attributes)
    expect_identical(saved(spec)$names, spec$names, label = label)
    expect_identical(
      change_stats(saved(spec), node_attributes, NULL, 2, one_dyad),
      change_stats(spec, node_attributes, NULL, 2, one_dyad),
      label = label
    )
    steps <- lapply(list(spec, saved(spec)), function(model_spec) {
      simulate_stergm(NULL, 2, model_spec, NULL,
        seq_along(model_spec$names) / 10, NULL, node_attributes,
        stergm_control(exact = "types"), 3,
        seed = 1
      )
    })
    expect_identical(steps[[2]], steps[[1]], label = label)
  }
})

test_that("a saved spec matches categories written under any scipen", {
  node_attributes <- list(g = c(1e-4, 1e5, 1 / 3, 123456789.123456789))
  dyads <- rbind(1:2, 3:4)
  for (scipen in c(-9, 0, 999)) {
    spec <- local({
      old <- options(scipen = scipen)
      on.exit(options(old))
      ergm_spec(~ nodefactor("g"), node_attributes)
    })
    expect_identical(
      change_stats(saved(spec), node_attributes, NULL, 4, dyads),
      change_stats(spec, node_attributes, NULL, 4, dyads),
      label = paste("scipen", scipen)
    )
  }
})

test_that("a saved spec matches numbers written under any OutDec", {
  dyads <- rbind(1:2)
  for (case in list(
    list(options = list(OutDec = ","), values = c(0.1, 1)),
    list(options = list(scipen = 100), values = c(1e23, 1)),
    list(options = list(OutDec = ",", scipen = -9), values = c(0.25, 2.5e-8))
  )) {
    node_attributes <- list(g = case$values)
    spec <- local({
      old <- options(case$options)
      on.exit(options(old))
      ergm_spec(
        ~ nodefactor("g") + nodematch("g", levels = 1), node_attributes,
        ~ blocks("g", levels2 = 3)
      )
    })
    expect_length(spec$definition$blocks, 1)
    saved_labels <- unlist(spec$definition$attributes[[1]]$levels)
    expect_false(any(grepl("[, ]", saved_labels)))
    expect_identical(
      change_stats(saved(spec), node_attributes, NULL, 2, dyads),
      change_stats(spec, node_attributes, NULL, 2, dyads),
      label = deparse1(case)
    )
  }
})

test_that("a missing value is no saved level", {
  spec <- saved(ergm_spec(~ nodefactor("g"), list(g = 1:2)))
  for (missing_value in list(c(NA_real_, 2), c(NA_integer_, 2L), c(NaN, 2))) {
    expect_error(
      change_stats(spec, list(g = missing_value), NULL, 2, one_dyad),
      "node 1 has the value NA, not one of the levels",
      class = "ergmkit_error", label = deparse1(missing_value)
    )
  }
})

test_that("a missing string is no level, even beside a label \"NA\"", {
  spec <- ergm_spec(~ nodefactor("g"), list(g = c("NA", "B")))
  missing_values <- list(
    c(NA, "B"), factor(c(NA, "B")), factor(c(NA, "B"), exclude = NULL)
  )
  for (model_spec in list(spec, saved(spec))) {
    for (values in missing_values) {
      expect_error(
        change_stats(model_spec, list(g = values), NULL, 2, one_dyad),
        "node 1 has the value NA, not one of the levels",
        class = "ergmkit_error", label = deparse1(values)
      )
    }
    for (values in list(c("NA", "B"), factor(c("NA", "B")))) {
      expect_identical(
        unname(change_stats(model_spec, list(g = values), NULL, 2, one_dyad)),
        matrix(c(1, 1), nrow = 1),
        label = deparse1(values)
      )
    }
  }
})

test_that("values of another type than the levels match their labels", {
  cases <- list(
    list(
      levels = 1:2,
      accepted = list(c(1, 2), c("1", "2"), factor(1:2)),
      refused = list(
        c("01", "02"), c("1e+00", "2e+00"), factor(c("01", "02"))
      )
    ),
    list(
      levels = c(1e5, 2e5),
      accepted = list(c(1e5, 2e5), c("1e+05", "2e+05")),
      refused = list(c("100000", "200000"))
    ),
    list(
      levels = 0:1,
      accepted = list(c(0, 1), c(FALSE, TRUE), c("0", "1")),
      refused = list(c("FALSE", "TRUE"))
    ),
    list(
      levels = c(FALSE, TRUE),
      accepted = list(
        c(TRUE, FALSE), c("TRUE", "FALSE"), factor(c("TRUE", "FALSE")),
        c(1L, 0L)
      ),
      refused = list(c("1", "0"))
    ),
    list(
      levels = c("0", "1"),
      accepted = list(c("0", "1"), c(0, 1), c(FALSE, TRUE)),
      refused = list(c("FALSE", "TRUE"))
    )
  )
  for (case in cases) {
    spec <- local({
      old <- options(scipen = 0)
      on.exit(options(old))
      ergm_spec(~ nodefactor("g"), list(g = case$levels))
    })
    for (model_spec in list(spec, saved(spec))) {
      for (values in case$accepted) {
        expect_identical(
          unname(
            change_stats(model_spec, list(g = values), NULL, 2, one_dyad)
          ),
          matrix(c(1, 1), nrow = 1),
          label = deparse1(values)
        )
      }
      for (values in case$refused) {
        expect_error(
          change_stats(model_spec, list(g = values), NULL, 2, one_dyad),
          "node 1 has the value .*, not one of the levels",
          class = "ergmkit_error", label = deparse1(values)
        )
      }
    }
  }
})

test_that("a sync codes strings by label, saved or not; refused, it is void", {
  g <- rep(1:2, 10)
  spec <- ergm_spec(~ edges + nodefactor("g"), list(g = g))
  compile <- function(model_spec) {
    compile_stergm(
      NULL, 20, model_spec, NULL, c(-2, 0, 1), NULL, list(g = g),
      stergm_control(exact = "types")
    )
  }
  refused <- list(sprintf("%02d", g), replace(as.character(g), 1, NA))
  swapped <- 3L - g
  for (model_spec in list(spec, saved(spec))) {
    model <- compile(model_spec)
    for (values in refused) {
      expect_error(
        compiled_sync(model, 20, list(g = values), NULL),
        "node 1 has the value",
        class = "ergmkit_error", label = deparse1(values)
      )
    }
    untouched <- compile(spec)
    expect_identical(
      compiled_step(model, 2, seed = 1), compiled_step(untouched, 2, seed = 1)
    )
    compiled_sync(model, 20, list(g = as.character(swapped)), NULL)
    by_numbers <- compiled_sync(compile(spec), 20, list(g = swapped), NULL)
    expect_identical(
      compiled_step(model, 2, seed = 2), compiled_step(by_numbers, 2, seed = 2)
    )
  }
})

test_that("a number matches only a label R writes for it", {
  for (labels in list(c("1.0", "1.00"), c("01", "02"))) {
    spec <- ergm_spec(~ nodefactor("g"), list(g = labels))
    for (model_spec in list(spec, saved(spec))) {
      expect_error(
        change_stats(model_spec, list(g = c(1, 2)), NULL, 2, one_dyad),
        "node 1 has the value 1, not one of the levels",
        class = "ergmkit_error", label = toString(labels)
      )
      expect_identical(
        unname(change_stats(model_spec, list(g = labels), NULL, 2, one_dyad)),
        matrix(c(1, 1), nrow = 1)
      )
    }
  }
  limit <- 2^63
  for (case in list(
    list(label = "-9223372036854775809", value = -limit),
    list(label = "9223372036854775807", value = limit)
  )) {
    spec <- ergm_spec(~ nodefactor("g"), list(g = rep(case$label, 2)))
    for (model_spec in list(spec, saved(spec))) {
      expect_error(
        change_stats(
          model_spec, list(g = rep(case$value, 2)), NULL, 2,
          one_dyad
        ),
        "not one of the levels",
        class = "ergmkit_error", label = case$label
      )
    }
  }
})

test_that("a number two labels write is refused; their strings are not", {
  labels <- c("100000", "1e+05")
  spec <- ergm_spec(~ nodefactor("g"), list(g = labels))
  expect_identical(spec$names, c("nodefactor.g.100000", "nodefactor.g.1e+05"))
  for (model_spec in list(spec, saved(spec))) {
    expect_error(
      change_stats(model_spec, list(g = rep(1e5, 2)), NULL, 2, one_dyad),
      "levels \"100000\" and \"1e\\+05\" both write",
      class = "ergmkit_error"
    )
    for (k in 1:2) {
      expect_identical(
        unname(change_stats(
          model_spec, list(g = rep(labels[k], 2)), NULL, 2, one_dyad
        )),
        matrix(replace(c(0, 0), k, 2), nrow = 1)
      )
    }
  }
})

test_that("numbers beyond the signed 64-bit range are not other levels", {
  limit <- 2^63
  cases <- list(
    list(levels = 1e20, value = 2e20),
    list(levels = limit, value = limit + 2048),
    list(levels = -limit, value = -limit - 2048),
    list(levels = c(-limit, -limit + 4096), value = -limit - 4096)
  )
  for (case in cases) {
    node_attributes <- list(g = rep(case$levels, length.out = 2))
    spec <- ergm_spec(~ nodefactor("g"), node_attributes)
    expect_error(
      change_stats(spec, list(g = rep(case$value, 2)), NULL, 2, one_dyad),
      "not one of the levels",
      class = "ergmkit_error", label = deparse1(case)
    )
    expect_identical(
      sum(change_stats(spec, node_attributes, NULL, 2, one_dyad)), 2,
      label = deparse1(case)
    )
  }
})

test_that("a numeric term reads numbers or logicals, never factor codes", {
  numbers <- list(x = c(10, 20))
  spec <- ergm_spec(~ nodecov("x"), numbers)
  as_factor <- list(x = factor(c("10", "20")))
  expect_error(
    ergm_spec(~ nodecov("x"), as_factor), "not numeric",
    class = "ergmkit_error"
  )
  expect_error(
    change_stats(spec, as_factor, NULL, 2, one_dyad),
    "attribute `x`: a factor",
    class = "ergmkit_error"
  )
  expect_error(
    compile_stergm(
      NULL, 2, spec, NULL, 1, NULL, as_factor,
      stergm_control(exact = "thinning")
    ),
    "attribute `x`: a factor",
    class = "ergmkit_error"
  )
  model <- compile_stergm(
    NULL, 2, spec, NULL, 1, NULL, numbers,
    stergm_control(exact = "thinning")
  )
  expect_error(
    compiled_sync(model, 2, as_factor, NULL), "attribute `x`: a factor",
    class = "ergmkit_error"
  )
  logicals <- list(x = c(TRUE, TRUE))
  expect_identical(
    unname(change_stats(
      ergm_spec(~ nodecov("x"), logicals), logicals, NULL, 2, one_dyad
    )),
    matrix(2, nrow = 1)
  )
})

test_that("a logical attribute's statistics are ergm's", {
  skip_if_not_installed("ergm")
  nw <- network::network.initialize(4, directed = FALSE)
  nw <- network::set.vertex.attribute(nw, "x", c(TRUE, FALSE, TRUE, TRUE))
  nw <- network::add.edges(nw, c(1, 2), c(3, 4))
  spec <- ergm_spec(~ nodecov("x") + absdiff("x"), nw)
  dyads <- rbind(c(1, 3), c(2, 4))
  expect_identical(
    colSums(change_stats(
      spec, list(x = c(TRUE, FALSE, TRUE, TRUE)), NULL, 4, dyads
    )),
    summary(nw ~ nodecov("x") + absdiff("x"))
  )
})

test_that("a factor still codes categories by its labels", {
  spec <- ergm_spec(~ nodefactor("g"), list(g = c("a", "b")))
  expect_identical(
    change_stats(
      spec, list(g = factor(c("b", "a"), c("b", "a"))), NULL, 2,
      one_dyad
    ),
    change_stats(spec, list(g = c("b", "a")), NULL, 2, one_dyad)
  )
})

test_that("an attribute name given twice is an error, and a sync refused", {
  twice <- list(x = c(1, 1), x = c(10, 10))
  once <- list(x = c(1, 1))
  expect_error(
    ergm_spec(~ nodecov("x"), twice), "attribute `x` is given twice",
    class = "ergmkit_error"
  )
  spec <- ergm_spec(~ nodecov("x"), once)
  expect_error(
    change_stats(spec, twice, NULL, 2, one_dyad), "given twice",
    class = "ergmkit_error"
  )
  control <- stergm_control(exact = "thinning")
  expect_error(
    compile_stergm(NULL, 2, spec, NULL, 1, NULL, twice, control),
    "given twice",
    class = "ergmkit_error"
  )
  model <- compile_stergm(NULL, 2, spec, NULL, 1, NULL, once, control)
  untouched <- compile_stergm(NULL, 2, spec, NULL, 1, NULL, once, control)
  expect_error(
    compiled_sync(model, 2, twice, NULL), "given twice",
    class = "ergmkit_error"
  )
  expect_identical(
    compiled_step(model, 3, seed = 1), compiled_step(untouched, 3, seed = 1)
  )
})
