## Attributes: their coding through a saved spec, at the edges of the dense
## lookup, by the kind of term that reads them, and by name

one_dyad <- matrix(1:2, nrow = 1)

saved <- function(spec) parse_spec(spec_json(spec))

attribute_named <- function(name, values) stats::setNames(list(values), name)

as_bytes <- function(x) {
  Encoding(x) <- "bytes"
  x
}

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
  # accepted values in the levels' order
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
        c(FALSE, TRUE), c("FALSE", "TRUE"), factor(c("FALSE", "TRUE")),
        c(0L, 1L)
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
      # both nodes of the dyad in one level, so that swapped codes show
      for (values in case$accepted) {
        for (level in 1:2) {
          expect_identical(
            unname(change_stats(
              model_spec, list(g = values[c(level, level)]), NULL, 2, one_dyad
            )),
            matrix(replace(c(0, 0), level, 2), nrow = 1),
            label = paste(deparse1(values), "level", level)
          )
        }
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

test_that("a logical takes its own label, then its number's; a number too", {
  change_of <- function(model_spec, values) {
    n_nodes <- length(values)
    dyads <- matrix(seq_len(n_nodes), ncol = 2, byrow = TRUE)
    change_stats(model_spec, list(g = values), NULL, n_nodes, dyads)
  }
  # each dyad within one level; `as_labels`, the labels the values must take
  cases <- list(
    list(labels = c("1", "TRUE"), values = c(1, 1), as_labels = c("1", "1")),
    list(
      labels = c("1", "TRUE"), values = c(TRUE, TRUE),
      as_labels = c("TRUE", "TRUE")
    ),
    list(
      labels = c("0", "1", "FALSE", "TRUE"), values = c(1, 1, 0, 0),
      as_labels = c("1", "1", "0", "0")
    ),
    list(
      labels = c("0", "1", "FALSE", "TRUE"),
      values = c(TRUE, TRUE, FALSE, FALSE),
      as_labels = c("TRUE", "TRUE", "FALSE", "FALSE")
    ),
    list(
      labels = c("0", "1"), values = c(TRUE, TRUE, FALSE, FALSE),
      as_labels = c("1", "1", "0", "0")
    ),
    list(
      labels = c("FALSE", "TRUE"), values = c(1, 1, 0, 0),
      as_labels = c("TRUE", "TRUE", "FALSE", "FALSE")
    )
  )
  for (case in cases) {
    spec <- ergm_spec(~ nodefactor("g"), list(g = case$labels))
    for (model_spec in list(spec, saved(spec))) {
      expect_identical(
        change_of(model_spec, case$values),
        change_of(model_spec, case$as_labels),
        label = deparse1(case[c("labels", "values")])
      )
    }
  }
})

test_that("strings match in UTF-8 whatever their encoding, saved or not", {
  # two texts, one byte sequence: `latin1` in Latin-1, `utf8` in UTF-8
  latin1 <- iconv("\u00c3\u00a9", "UTF-8", "latin1")
  utf8 <- "\u00e9"
  expect_identical(charToRaw(latin1), charToRaw(utf8))
  g <- c(latin1, utf8, "B")
  spec <- ergm_spec(~ nodefactor("g"), list(g = g))
  column <- function(value) match(paste0("nodefactor.g.", value), spec$names)
  expected <- matrix(0, 2, 3)
  expected[1, column(c(latin1, "B"))] <- 1
  expected[2, column(c(utf8, "B"))] <- 1
  dyads <- rbind(c(1, 3), c(2, 3))
  with_na <- ergm_spec(~ nodefactor("g"), list(g = c(latin1, "NA")))
  for (saving in c(FALSE, TRUE)) {
    model_spec <- if (saving) saved(spec) else spec
    for (values in list(g, factor(g))) {
      expect_identical(
        unname(change_stats(model_spec, list(g = values), NULL, 3, dyads)),
        expected,
        label = paste(class(values), if (saving) "saved")
      )
    }
    model_spec <- if (saving) saved(with_na) else with_na
    for (values in list(c(latin1, NA), factor(c(latin1, NA)))) {
      expect_error(
        change_stats(model_spec, list(g = values), NULL, 2, one_dyad),
        "node 2 has the value NA, not one of the levels",
        class = "ergmkit_error", label = class(values)
      )
    }
    expect_identical(
      unname(change_stats(
        model_spec, list(g = c(latin1, "NA")), NULL, 2, one_dyad
      )),
      matrix(c(1, 1), nrow = 1)
    )
  }
})

test_that("a sync codes strings in UTF-8 whatever their encoding", {
  latin1 <- iconv("\u00c3\u00a9", "UTF-8", "latin1")
  g <- rep(c(latin1, "\u00e9", "B"), 10)
  spec <- ergm_spec(~ edges + nodefactor("g"), list(g = g))
  for (model_spec in list(spec, saved(spec))) {
    synced <- function(values) {
      model <- compile_stergm(
        NULL, 30, model_spec, NULL, c(-2, 1.5, -1.5, 0.5), NULL,
        list(g = enc2utf8(g)), stergm_control(exact = "types")
      )
      compiled_sync(model, 30, list(g = values), NULL)
    }
    reordered <- rev(g)
    by_utf8 <- compiled_step(synced(enc2utf8(reordered)), 2, seed = 1)
    for (values in list(reordered, factor(reordered))) {
      expect_identical(
        compiled_step(synced(values), 2, seed = 1), by_utf8,
        label = class(values)
      )
    }
  }
})

test_that("attributes are taken by their names' text, in either order", {
  # two names, one byte sequence: `utf8` in UTF-8, `latin1` in Latin-1
  utf8 <- "\u00e9"
  latin1 <- iconv("\u00c3\u00a9", "UTF-8", "latin1")
  expect_identical(charToRaw(latin1), charToRaw(utf8))
  all_a <- rep("A", 20)
  all_b <- rep("B", 20)
  both <- stats::setNames(list(all_a, all_b), c(utf8, latin1))
  spec <- ergm_spec(
    ~ edges + nodefactor("\u00e9"), attribute_named(utf8, c("A", "B"))
  )
  for (model_spec in list(spec, saved(spec))) {
    compile <- function(node_attributes) {
      compile_stergm(
        NULL, 20, model_spec, NULL, c(-4, 3, -6), NULL, node_attributes,
        stergm_control(exact = "types")
      )
    }
    by_a <- compiled_step(compile(attribute_named(utf8, all_a)), 1, seed = 1)
    by_b <- compiled_step(compile(attribute_named(utf8, all_b)), 1, seed = 1)
    expect_false(identical(by_a, by_b))
    for (column_order in list(1:2, 2:1)) {
      node_attributes <- both[column_order]
      label <- paste("order", toString(column_order))
      expect_identical(
        unname(change_stats(model_spec, node_attributes, NULL, 20, one_dyad)),
        matrix(c(1, 2, 0), nrow = 1),
        label = label
      )
      expect_identical(
        compiled_step(compile(node_attributes), 1, seed = 1), by_a,
        label = label
      )
      synced <- compiled_sync(
        compile(attribute_named(utf8, all_b)), 20, node_attributes, NULL
      )
      expect_identical(compiled_step(synced, 1, seed = 1), by_a, label = label)
    }
  }
})

test_that("a name in another encoding is the same attribute only as text", {
  utf8 <- "\u00e9"
  latin1_e <- iconv(utf8, "UTF-8", "latin1") # the same text, the byte e9
  latin1 <- iconv("\u00c3\u00a9", "UTF-8", "latin1") # utf8's bytes
  all_a <- rep("A", 20)
  all_b <- rep("B", 20)
  model_formula <- ~ edges + nodefactor("\u00e9")
  spec <- ergm_spec(model_formula, attribute_named(utf8, c("A", "B")))
  expect_identical(
    ergm_spec(model_formula, attribute_named(latin1_e, c("A", "B")))$json,
    spec$json
  )
  compile <- function(node_attributes) {
    compile_stergm(
      NULL, 20, spec, NULL, c(-4, 3, -6), NULL, node_attributes,
      stergm_control(exact = "types")
    )
  }
  step_of <- function(model) compiled_step(model, 1, seed = 1)
  by_a <- step_of(compile(attribute_named(utf8, all_a)))
  in_latin1 <- attribute_named(latin1_e, all_a)
  expect_identical(
    change_stats(spec, in_latin1, NULL, 20, one_dyad),
    change_stats(spec, attribute_named(utf8, all_a), NULL, 20, one_dyad)
  )
  expect_identical(step_of(compile(in_latin1)), by_a)
  synced <- compiled_sync(
    compile(attribute_named(utf8, all_b)), 20, in_latin1, NULL
  )
  expect_identical(step_of(synced), by_a)

  model <- compile(attribute_named(utf8, all_b))
  twice <- "attribute `\u00e9` is given twice"
  missing_value <- "node 2 has the value NA, not one of the levels"
  # the attributes given, the refusal, and a sync's refusal
  refusals <- list(
    list(
      attribute_named(latin1, all_a), "attribute `\u00e9` is missing",
      "no attribute `\u00e9`"
    ),
    list(c(attribute_named(utf8, all_a), in_latin1), twice, twice),
    list(
      attribute_named(latin1_e, replace(all_a, 2, NA)), missing_value,
      missing_value
    )
  )
  for (refusal in refusals) {
    expect_error(
      change_stats(spec, refusal[[1]], NULL, 20, one_dyad), refusal[[2]],
      class = "ergmkit_error", info = refusal[[2]]
    )
    expect_error(
      compile(refusal[[1]]), refusal[[2]],
      class = "ergmkit_error", info = refusal[[2]]
    )
    expect_error(
      compiled_sync(model, 20, refusal[[1]], NULL), refusal[[3]],
      class = "ergmkit_error", info = refusal[[3]]
    )
  }
  expect_error(
    ergm_spec(model_formula, c(attribute_named(utf8, "A"), in_latin1)), twice,
    class = "ergmkit_error"
  )
  untouched <- compile(attribute_named(utf8, all_b))
  expect_identical(step_of(model), step_of(untouched))
})

test_that("names, strings and labels marked bytes or invalid are refused", {
  utf8 <- "\u00e9"
  as_factor <- function(labels) {
    structure(seq_along(labels), levels = labels, class = "factor")
  }
  model_formula <- ~ edges + nodefactor("\u00e9")
  values <- c("A", utf8)
  spec <- ergm_spec(model_formula, attribute_named(utf8, values))
  compile <- function(node_attributes) {
    compile_stergm(
      NULL, 2, spec, NULL, c(-1, 1, 1), NULL, node_attributes,
      stergm_control(exact = "types")
    )
  }
  # the strings of an attribute the model does not read are not checked
  unread <- c(attribute_named(utf8, values), list(other = as_bytes(utf8)))
  expect_no_error(change_stats(spec, unread, NULL, 2, one_dyad))
  expect_no_error(compile(unread))
  expect_no_error(
    compiled_sync(compile(attribute_named(utf8, values)), 2, unread, NULL)
  )
  model <- compile(attribute_named(utf8, values))

  bytes <- "is marked \"bytes\": its encoding is unknown"
  refusals <- list(
    list(attribute_named(as_bytes(utf8), values), "name of attribute 1"),
    list(
      c(attribute_named(utf8, values), attribute_named(as_bytes(utf8), 1:2)),
      "name of attribute 2"
    ),
    list(
      attribute_named(utf8, c("A", as_bytes(utf8))),
      "attribute `\u00e9`: the value of node 2"
    ),
    list(
      attribute_named(utf8, as_factor(c("A", as_bytes(utf8)))),
      "attribute `\u00e9`: factor label 2"
    )
  )
  refusals <- lapply(refusals, function(refusal) {
    list(refusal[[1]], paste(refusal[[2]], bytes))
  })
  # the byte e9, which enc2utf8() leaves as it is in a UTF-8 session
  if (l10n_info()[["UTF-8"]]) {
    invalid <- rawToChar(as.raw(0xe9))
    refusals <- c(refusals, list(
      list(
        attribute_named(invalid, values),
        "name of attribute 1 is not valid UTF-8"
      ),
      list(
        attribute_named(utf8, c("A", invalid)),
        "the value of node 2 is not valid UTF-8"
      ),
      list(
        attribute_named(utf8, as_factor(c("A", invalid))),
        "factor label 2 is not valid UTF-8"
      )
    ))
  }
  for (refusal in refusals) {
    entry_points <- list(
      ergm_spec = function(x) ergm_spec(model_formula, x),
      change_stats = function(x) change_stats(spec, x, NULL, 2, one_dyad),
      compile_stergm = compile,
      compiled_sync = function(x) compiled_sync(model, 2, x, NULL)
    )
    for (entry_point in names(entry_points)) {
      expect_error(
        entry_points[[entry_point]](refusal[[1]]), refusal[[2]],
        fixed = TRUE, class = "ergmkit_error",
        info = paste(entry_point, refusal[[2]])
      )
    }
  }
  untouched <- compile(attribute_named(utf8, values))
  expect_identical(
    compiled_step(model, 2, seed = 1), compiled_step(untouched, 2, seed = 1)
  )
})

test_that("names are checked when the model reads no attribute", {
  edges_only <- ergm_spec(~edges, list())
  compile <- function(node_attributes) {
    compile_stergm(
      NULL, 2, edges_only, NULL, -1, NULL, node_attributes,
      stergm_control(exact = "thinning")
    )
  }
  # the values of an attribute the model does not read are not checked
  unread <- list(g = as_bytes(rep("\u00e9", 2)))
  expect_identical(unique(Encoding(unread$g)), "bytes")
  expect_no_error(change_stats(edges_only, unread, NULL, 2, one_dyad))
  expect_no_error(compile(unread))
  expect_no_error(compiled_sync(compile(list()), 2, unread, NULL))

  model <- compile(list())
  refusals <- list(
    list(list(g = 1:2, g = 2:1), "attribute `g` is given twice"),
    list(
      attribute_named(as_bytes("\u00e9"), 1:2),
      "the name of attribute 1 is marked \"bytes\""
    )
  )
  if (l10n_info()[["UTF-8"]]) {
    refusals <- c(refusals, list(list(
      attribute_named(rawToChar(as.raw(0xe9)), 1:2),
      "the name of attribute 1 is not valid UTF-8"
    )))
  }
  entry_points <- list(
    change_stats = function(x) change_stats(edges_only, x, NULL, 2, one_dyad),
    compile_stergm = compile,
    compiled_sync = function(x) compiled_sync(model, 2, x, NULL)
  )
  for (refusal in refusals) {
    for (entry_point in names(entry_points)) {
      expect_error(
        entry_points[[entry_point]](refusal[[1]]), refusal[[2]],
        fixed = TRUE, class = "ergmkit_error",
        info = paste(entry_point, refusal[[2]])
      )
    }
  }
  untouched <- compile(list())
  expect_identical(
    compiled_step(model, 2, seed = 1), compiled_step(untouched, 2, seed = 1)
  )
})

test_that("a network's names are checked before its values are read", {
  skip_if_not_installed("network")
  # a name, and a part of the error it gets
  cases <- list(list(
    as_bytes("\u00e9"), "the network's attribute names cannot be listed"
  ))
  if (l10n_info()[["UTF-8"]]) {
    cases <- c(cases, list(list(
      rawToChar(as.raw(0xe9)), "is not valid UTF-8"
    )))
  }
  read_names <- new.env()
  local_mocked_bindings(
    get.vertex.attribute = function(x, attrname, ...) {
      read_names$names <- c(read_names$names, attrname)
    },
    .package = "network"
  )
  for (case in cases) {
    marked_network <- network::network.initialize(2, directed = FALSE)
    # set directly: network's setter can drop the mark
    marked_network$val <- lapply(marked_network$val, function(vertex) {
      c(vertex, stats::setNames(list(1), case[[1]]))
    })
    stored <- unlist(lapply(marked_network$val, names))
    is_kept <- vapply(stored, function(name) {
      identical(charToRaw(name), charToRaw(case[[1]])) &&
        identical(Encoding(name), Encoding(case[[1]]))
    }, TRUE)
    expect_identical(sum(is_kept), 2L)
    read_names$names <- character()
    refusal <- expect_error(
      ergm_spec(~edges, marked_network), case[[2]],
      fixed = TRUE, class = "ergmkit_error"
    )
    expect_true(validUTF8(conditionMessage(refusal)))
    expect_length(read_names$names, 0)
  }
})

test_that("a number that writes a level's label: refused, matched read back", {
  levels_g <- rep(c(0.3, 0.7), 10)
  values <- replace(levels_g, 1, 0.1 + 0.2)
  expect_false(values[1] == 0.3)
  spec <- ergm_spec(~ edges + nodefactor("g"), list(g = levels_g))
  compile <- function(model_spec, g) {
    compile_stergm(
      NULL, 20, model_spec, NULL, c(-2, 1, -1), NULL, list(g = g),
      stergm_control(exact = "types")
    )
  }
  refused <- "node 1 has the value 0.30000000000000004, not one of the levels"
  expect_error(
    change_stats(spec, list(g = values), NULL, 20, one_dyad), refused,
    class = "ergmkit_error"
  )
  expect_error(compile(spec, values), refused, class = "ergmkit_error")
  expect_error(
    compiled_sync(compile(spec, levels_g), 20, list(g = values), NULL),
    refused,
    class = "ergmkit_error"
  )
  # read back, the spec has only the label "0.3", which 0.1 + 0.2 writes too
  read_back <- saved(spec)
  expect_identical(
    change_stats(read_back, list(g = values), NULL, 20, one_dyad),
    change_stats(read_back, list(g = levels_g), NULL, 20, one_dyad)
  )
  by_level <- compiled_step(compile(read_back, levels_g), 1, seed = 1)
  expect_identical(
    compiled_step(compile(read_back, values), 1, seed = 1), by_level
  )
  synced <- compiled_sync(
    compile(read_back, levels_g), 20, list(g = values), NULL
  )
  expect_identical(compiled_step(synced, 1, seed = 1), by_level)
  # a logical, as 1, against a level R writes "1"
  spec <- ergm_spec(~ nodefactor("g"), list(g = c(1 + 2^-52, 2)))
  expect_error(
    change_stats(spec, list(g = c(TRUE, TRUE)), NULL, 2, one_dyad),
    "node 1 has the value 1, not one of the levels",
    class = "ergmkit_error"
  )
  expect_identical(
    unname(change_stats(
      saved(spec), list(g = c(TRUE, TRUE)), NULL, 2, one_dyad
    )),
    matrix(c(2, 0), nrow = 1)
  )
})

test_that("a date matches by number before saving, and as text after", {
  dates <- as.Date(c("2020-01-01", "2020-01-02"))
  spec <- ergm_spec(~ nodefactor("g"), list(g = dates))
  expect_identical(
    unlist(saved(spec)$definition$attributes[[1]]$levels),
    c("2020-01-01", "2020-01-02")
  )
  first <- matrix(c(2, 0), nrow = 1)
  change_of <- function(model_spec, values) {
    unname(change_stats(model_spec, list(g = values), NULL, 2, one_dyad))
  }
  expect_identical(change_of(spec, dates[c(1, 1)]), first)
  for (model_spec in list(spec, saved(spec))) {
    expect_identical(change_of(model_spec, rep("2020-01-01", 2)), first)
  }
  expect_error(
    change_of(saved(spec), dates[c(1, 1)]),
    "node 1 has the value 18262, not one of the levels",
    class = "ergmkit_error"
  )
})

test_that("attributes already in UTF-8 reach the engine uncopied", {
  skip_if_not(capabilities("profmem"))
  g <- factor(rep(c("A", "B"), 10))
  spec <- ergm_spec(~ edges + nodefactor("g"), list(g = g))
  model <- compile_stergm(
    NULL, 20, spec, NULL, c(-2, 1, 1), NULL, list(g = g),
    stergm_control(exact = "types")
  )
  copies_of <- function(values, entry_point) {
    tracemem(values)
    on.exit(untracemem(values))
    sum(grepl("^tracemem\\[", capture.output(invisible(entry_point(values)))))
  }
  for (values in list(g, as.character(g))) {
    expect_identical(
      copies_of(values, function(x) {
        compiled_sync(model, 20, list(g = x), NULL)
      }),
      0L,
      label = class(values)
    )
    expect_identical(
      copies_of(values, function(x) {
        change_stats(spec, list(g = x), NULL, 20, one_dyad)
      }),
      0L,
      label = class(values)
    )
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

test_that("a large number matches its label in either notation, saved or not", {
  for (value in c(1e23, 2^70, -1.2345678901234567e22)) {
    node_attributes <- list(g = rep(value, 2))
    for (scipen in c(0, 100)) {
      spec <- local({
        old <- options(scipen = scipen)
        on.exit(options(old))
        ergm_spec(~ nodefactor("g"), list(g = c(value, 1)))
      })
      saved_labels <- unlist(spec$definition$attributes[[1]]$levels)
      expect_identical(any(grepl("e", saved_labels)), scipen == 0)
      # a refusal as its message, so that a failure shows the labels
      read_back <- tryCatch(
        change_stats(saved(spec), node_attributes, NULL, 2, one_dyad),
        ergmkit_error = conditionMessage
      )
      expect_identical(
        read_back, change_stats(spec, node_attributes, NULL, 2, one_dyad),
        label = paste("read back, labels", toString(saved_labels))
      )
    }
  }
})

test_that("a compiled model syncs a large number by its label, saved or not", {
  node_attributes <- list(g = rep(c(1e23, 1), 10))
  spec <- local({
    old <- options(scipen = 100)
    on.exit(options(old))
    ergm_spec(~ edges + nodefactor("g"), node_attributes)
  })
  steps <- lapply(list(spec, saved(spec)), function(model_spec) {
    model <- compile_stergm(
      NULL, 20, model_spec, NULL, c(-2, 1, -1), NULL, node_attributes,
      stergm_control(exact = "types")
    )
    compiled_step(compiled_sync(model, 20, node_attributes, NULL), 2, seed = 1)
  })
  expect_identical(steps[[2]], steps[[1]])
})

test_that("a large number two labels write is refused; their strings are not", {
  written_with <- function(scipen) {
    old <- options(scipen = scipen)
    on.exit(options(old))
    trimws(as.character(1e23))
  }
  labels <- c(written_with(999), written_with(-9))
  spec <- ergm_spec(~ nodefactor("g"), list(g = labels))
  for (model_spec in list(spec, saved(spec))) {
    expect_error(
      change_stats(model_spec, list(g = rep(1e23, 2)), NULL, 2, one_dyad),
      "both write",
      class = "ergmkit_error"
    )
    for (label in labels) {
      stats <- change_stats(
        model_spec, list(g = rep(label, 2)), NULL, 2, one_dyad
      )
      expect_identical(
        stats[1, ], 2 * (colnames(stats) == paste0("nodefactor.g.", label)),
        label = label, ignore_attr = TRUE
      )
    }
  }
})

test_that("a large number takes the label R writes for it here, of two", {
  # 1e23's fixed label on Linux and macOS, then on Windows
  spellings <- c("99999999999999991611392", "99999999999999991618642")
  written <- local({
    old <- options(scipen = 999)
    on.exit(options(old))
    trimws(as.character(1e23))
  })
  expect_true(written %in% spellings)
  spec <- ergm_spec(~ nodefactor("g"), list(g = spellings))
  for (model_spec in list(spec, saved(spec))) {
    stats <- change_stats(
      model_spec, list(g = rep(1e23, 2)), NULL, 2, one_dyad
    )
    expect_identical(
      stats[1, ], 2 * (colnames(stats) == paste0("nodefactor.g.", written)),
      ignore_attr = TRUE
    )
  }
})

compile_on_labels <- function(model_spec, g) {
  compile_stergm(
    NULL, 20, model_spec, NULL, c(-2, 1, -1), NULL, list(g = g),
    stergm_control(exact = "types")
  )
}

test_that("on Windows, numbers match the labels R writes before the call", {
  writes_number_labels <- number_labels
  local_mocked_bindings(
    is_windows = function() TRUE,
    number_labels = function(numbers) {
      labels <- writes_number_labels(numbers)
      labels$fixed[numbers == 1e23] <- "99999999999999991618642"
      labels
    }
  )
  spellings <- c("99999999999999991611392", "99999999999999991618642")
  spec <- ergm_spec(~ nodefactor("g"), list(g = spellings))
  for (model_spec in list(spec, saved(spec))) {
    expect_identical(
      unname(change_stats(
        model_spec, list(g = rep(1e23, 2)), NULL, 2, one_dyad
      )),
      matrix(c(0, 2), nrow = 1)
    )
  }
  spec <- ergm_spec(~ edges + nodefactor("g"), list(g = rep(spellings, 10)))
  by_label <- compiled_step(
    compile_on_labels(spec, rep(spellings[2], 20)), 2,
    seed = 1
  )
  for (model_spec in list(spec, saved(spec))) {
    model <- compile_on_labels(model_spec, rep(1e23, 20))
    expect_identical(compiled_step(model, 2, seed = 1), by_label)
    synced <- compiled_sync(
      compile_on_labels(model_spec, rep(spellings, 10)), 20,
      list(g = rep(1e23, 20)), NULL
    )
    expect_identical(compiled_step(synced, 2, seed = 1), by_label)
  }
})

test_that("a masked .getNamespace does not change how numbers match labels", {
  local_mocked_bindings(is_windows = function() TRUE)
  spec <- saved(ergm_spec(~ edges + nodefactor("g"), list(g = rep(1:2, 10))))
  swapped <- compiled_step(compile_on_labels(spec, rep(2:1, 10)), 2, seed = 1)
  local({
    workspace <- globalenv()
    binding <- ".getNamespace"
    had_binding <- exists(binding, envir = workspace, inherits = FALSE)
    previous <- if (had_binding) get(binding, envir = workspace)
    assign(binding, function(...) {
      list2env(
        list(number_labels = function(v) c("1", "1e+00")),
        parent = baseenv()
      )
    }, envir = workspace)
    # the workspace's own binding back, or none, as before the test
    on.exit(if (had_binding) {
      assign(binding, previous, envir = workspace)
    } else {
      rm(list = binding, envir = workspace)
    })
    expect_identical(
      unname(change_stats(spec, list(g = c(2, 2)), NULL, 2, one_dyad)),
      matrix(c(1, 0, 2), nrow = 1)
    )
    synced <- compiled_sync(
      compile_on_labels(spec, rep(1:2, 10)), 20, list(g = rep(2:1, 10)), NULL
    )
    expect_identical(compiled_step(synced, 2, seed = 1), swapped)
  })
})

test_that("labels that fail to be written leave the model and the options", {
  local_mocked_bindings(is_windows = function() TRUE)
  spec <- saved(ergm_spec(~ edges + nodefactor("g"), list(g = rep(1:2, 10))))
  model <- compile_on_labels(spec, rep(1:2, 10))
  options_around <- local({
    old <- options(scipen = 3, OutDec = ",")
    on.exit(options(old))
    before <- options("scipen", "OutDec")
    local_mocked_bindings(level_labels = function(levels) stop("no labels"))
    expect_error(
      compiled_sync(model, 20, list(g = rep(2:1, 10)), NULL), "no labels"
    )
    list(before = before, after = options("scipen", "OutDec"))
  })
  expect_identical(options_around$after, options_around$before)
  untouched <- compile_on_labels(spec, rep(1:2, 10))
  expect_identical(
    compiled_step(model, 2, seed = 1), compiled_step(untouched, 2, seed = 1)
  )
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
