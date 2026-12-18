#' The model spec of an ergm formula
#'
#' Turns an ergm formula into an ergmkit model spec: the language-agnostic
#' description the Rust engine builds its model from (JSON, see
#' [spec_json()]). The spec keeps every level of every term (ergm's
#' `levels = TRUE`), so it does not depend on which levels a fit dropped; a
#' fit's coefficients map onto it by name ([spec_coefs()]).
#'
#' @section What is supported:
#' - **Terms:** `edges`, `nodematch` (`diff`, `levels`), `nodefactor`,
#'   `nodemix`, `nodecov`, `absdiff` (`pow`), `concurrent`, `degrange(from)`
#'   and `isolates`, each possibly in `offset()` (one term, no other
#'   argument). `concurrent`, `degrange` and `isolates` are dyad-dependent;
#'   the others, and blocks, are dyad-independent.
#' - **Attributes:** named by a string, or by a one-variable formula
#'   (`~race`).
#' - **Level selections:** `levels`, `levels2` and `base` keep every level in
#'   terms with a statistic per level or pair of levels; the statistics they
#'   drop get coefficient 0. For selections applied directly by `nodematch()`
#'   and `blocks()`, positions must be whole and in range, logical selections
#'   cannot be longer than the levels, and labels must match existing levels,
#'   a number's as R writes it in either notation (`2e+05` or `200000`).
#'   Use `I()` to match numeric values or factor labels directly.
#' - **Constraints:** `blocks(attr, b1levels, b2levels, levels, levels2)`,
#'   its arguments matched as ergm matches them; `levels2` selects level
#'   pairs by logicals or positions (every pair if `NULL`, none if omitted),
#'   and `b1levels` and `b2levels`, for bipartite networks, are not
#'   supported. Blocked dyads are structural
#'   zeros, where ergm fixes them at their observed state: the same model
#'   only if every blocked dyad is absent. A spec assumes it; [from_ergm()]
#'   refuses a fit whose network has an edge in a blocked dyad. In a STERGM
#'   step blocks are -Inf terms, so blocked dyads are proposed and rejected
#'   where tergm's proposal skips them: the same target, other dynamics
#'   within a step.
#' - **Networks:** undirected, not bipartite; [from_ergm()] refuses a fit on
#'   another network.
#'
#' Any other term, argument or constraint is an error that names it. A
#' formula or constraints formula with a missing side, or a sum missing an
#' operand, is an error before anything in either formula is evaluated.
#'
#' @param formula An ergm formula, `~ terms` or `network ~ terms`: the
#'   left-hand side is ignored.
#' @param node_attributes The nodes' attributes: a named list, a data frame,
#'   or a `network` or `networkLite` object. They give the levels of each
#'   categorical attribute: its sorted unique values, as ergm takes them. Give
#'   the fit's network ([from_ergm()] does): the levels are then the fit's,
#'   and a compiled model refuses a value outside them, with an error naming
#'   it, rather than simulating a level that has no coefficient ([spec_json()]
#'   says how values match levels). A numeric
#'   term reads numbers or logicals, as ergm does, never a factor's codes.
#'   Each name once, as text whatever its encoding. Names, and the strings
#'   and factor labels of the attributes read, must not be marked `"bytes"`
#'   (their encoding unknown) and must be valid UTF-8 once converted.
#' @param constraints `NULL` or `~.` for none, or a formula of `blocks()`
#'   terms; their `levels2` is checked even when `levels` selects no level.
#'   A left-hand side, which ergm takes as the name of one of its proposals
#'   (`"TNT" ~ blocks(...)`), must evaluate to one string: it chooses ergm's
#'   sampler when ergm fits or simulates, never the engine's
#'   ([stergm_control()] does), and is otherwise ignored.
#' @return An `ergmkit_spec`: `definition` (the spec, as a list), `json` (the
#'   same, as JSON), `names` (ergm's names of the statistics) and `levels`
#'   (each categorical attribute's levels as values, to code the nodes).
#' @seealso The spec's format, its terms and their statistics:
#'   `r ergmkit_link("The model spec", "README.md#the-model-spec-json")`, in
#'   ergmkit's README.
#' @examples
#' node_attributes <- list(
#'   race = rep(c("B", "H", "W"), 20), age = 20 + 1:60 %% 30
#' )
#' spec <- ergm_spec(
#'   ~ edges + nodefactor("race") + absdiff("age"), node_attributes
#' )
#' spec$names
#' @export
ergm_spec <- function(formula, node_attributes, constraints = NULL) {
  # both structures first: no term or proposal is evaluated for a malformed one
  check_model_formula(formula)
  check_constraints_formula(constraints)
  node_attributes <- node_attribute_list(node_attributes)
  env <- environment(formula) %||% parent.frame()
  levels_of <- attribute_levels_lookup(node_attributes)
  compiled_terms <- lapply(
    rhs_terms(formula), compile_term,
    env = env, levels_of = levels_of
  )
  compiled_blocks <- compile_blocks(constraints, levels_of)
  kinds <- list()
  for (compiled in c(compiled_terms, compiled_blocks)) {
    attribute <- compiled$attribute
    if (is.null(attribute)) next
    if (!is.null(kinds[[attribute]]) && kinds[[attribute]] != compiled$kind) {
      stop(ergmkit_error(
        "attribute `", attribute, "` is used both as categorical and as numeric"
      ))
    }
    kinds[[attribute]] <- compiled$kind
  }
  attribute_specs <- lapply(names(kinds), function(name) {
    if (kinds[[name]] == "numeric") {
      values <- node_attributes[[name]]
      if (!is.numeric(values) && !is.logical(values)) {
        stop(ergmkit_error(
          "attribute `", name, "` is not numeric (numbers or logicals)"
        ))
      }
      list(name = name, numeric = TRUE)
    } else {
      list(name = name, levels = as.list(level_labels(levels_of(name))))
    }
  })
  definition <- list(
    ergmkit = 1L,
    attributes = attribute_specs,
    terms = lapply(compiled_terms, `[[`, "term")
  )
  if (length(compiled_blocks)) {
    definition$blocks <- lapply(compiled_blocks, `[[`, "term")
  }
  categorical <- names(kinds)[unlist(kinds) == "categorical"]
  categorical_levels <- lapply(categorical, levels_of)
  new_spec(definition, stats::setNames(categorical_levels, categorical))
}

#' An `ergmkit_spec`, with ergm's names of its statistics
#'
#' @param definition The spec, as a list in the crate's format.
#' @param attribute_levels Each categorical attribute's levels, as R values,
#'   by name.
#' @param json The definition as JSON, or `NULL` to write it.
#' @noRd
new_spec <- function(definition, attribute_levels, json = NULL) {
  json <- json %||% engine_json(definition)
  n_statistics <- engine_value(.Call(wrap__rs_spec_n_stats, json))
  statistic_names <- vapply(
    statistic_spellings(definition, attribute_levels), `[[`, "", 1
  )
  if (length(statistic_names) != n_statistics) {
    stop(
      length(statistic_names), " names for the spec's ", n_statistics,
      " statistics: a bug in ergmkit"
    )
  }
  structure(
    list(
      definition = definition,
      json = json,
      names = statistic_names,
      levels = attribute_levels
    ),
    class = "ergmkit_spec"
  )
}

#' @export
print.ergmkit_spec <- function(x, ...) {
  describe <- function(attribute) {
    if (isTRUE(attribute$numeric)) {
      paste0(attribute$name, " (numeric)")
    } else {
      paste0(attribute$name, " (", length(attribute$levels), " levels)")
    }
  }
  attribute_descriptions <- vapply(x$definition$attributes, describe, "")
  cat(
    "ergmkit model spec:", length(x$definition$terms), "terms,",
    length(x$names), "statistics\n"
  )
  if (length(attribute_descriptions)) {
    cat("attributes:", paste(attribute_descriptions, collapse = ", "), "\n")
  }
  if (length(x$definition$blocks)) {
    blocked <- vapply(x$definition$blocks, `[[`, "", "attr")
    cat("blocks on:", paste(blocked, collapse = ", "), "\n")
  }
  cat("statistics:", paste(x$names, collapse = " "), "\n")
  invisible(x)
}

#' A spec as JSON, and back
#'
#' The JSON is the Rust crate's format (`ergmkit::ModelSpec`), the same for
#' every binding: a spec written from R can be read in another language. The
#' package installs a copy of the crate's reference example,
#' `system.file("extdata", "spec-example.json", package = "ergmkit")`: every
#' term, a numeric attribute and blocks.
#'
#' A categorical attribute's levels are saved as their labels only: their
#' text, as R writes them (`as.character()`, 15 significant digits for
#' numbers), a number's with `.` as decimal mark whatever `OutDec`, and no
#' padding.
#'
#' Nodes' values match levels by label. A string or a factor's label must be
#' a level's label, whatever the attribute's type: `"01"` is not the level
#' `1`. Strings are compared in UTF-8, whatever their encoding; one marked
#' `"bytes"`, or not valid UTF-8, is refused. A number
#' matches the level whose label R writes for it, in fixed or in scientific
#' notation (`0.0001` or `1e-04`), and a number that two labels write is
#' refused. A logical matches its text, `"TRUE"` or `"FALSE"`. As in R, `TRUE`
#' is 1 and `FALSE` is 0: each matches the other's label when its own is not
#' a level. A missing value matches no level, not even one labelled `"NA"`.
#'
#' A spec not read back matches numbers and logicals against numeric or
#' logical levels by value instead, exactly. Read back, it matches strings,
#' factors, and numbers and logicals without a class as it did, but for a
#' number, or a logical as 0 or 1, that is not a level but that R writes as a
#' level's label, as `0.1 + 0.2` for the level `0.3`: the spec refuses it,
#' and read back matches it to that level. A number with a class that writes
#' it otherwise, such as a date (`"2020-01-01"`), matches its level by number
#' before saving, and only as that text after: give such values as text,
#' which matches both.
#'
#' A number's label is written as the platform writes it: on Windows, R
#' writes large numbers in fixed notation with other last digits than on Linux
#' and macOS (`1e23` under `scipen = 100` as `99999999999999991618642`, not
#' `99999999999999991611392`). A spec read back on another platform than the
#' one that saved it can then refuse such a number or, if it has a level for
#' each spelling, match it to the other spelling's level, without an error.
#' Scientific labels (`1e+23`) are the same everywhere. To name a category
#' identically on every platform, give its value as its label's exact string.
#'
#' @inherit ergm_spec seealso
#' @param spec An `ergmkit_spec` ([ergm_spec()]).
#' @param file A path: to write to (`NULL` to return the text), or to read
#'   from.
#' @param text JSON text: one string, or lines. Never a file name or a URL:
#'   [read_spec()] reads a file.
#' @return `spec_json()`: the JSON text (invisibly when written to `file`),
#'   each number in it written to read back as the same double.
#'   `read_spec()` and `parse_spec()`: an `ergmkit_spec`.
#' @examples
#' # the crate's reference example: every term, a numeric attribute, blocks()
#' spec <- read_spec(
#'   system.file("extdata", "spec-example.json", package = "ergmkit")
#' )
#' spec
#' cat(spec_json(spec))
#' identical(parse_spec(spec_json(spec))$names, spec$names)
#' @export
spec_json <- function(spec, file = NULL) {
  text <- jsonlite::prettify(spec$json, indent = 2)
  if (is.null(file)) {
    return(text)
  }
  writeLines(text, file)
  invisible(text)
}

#' @rdname spec_json
#' @export
read_spec <- function(file) {
  parse_spec(readLines(file, warn = FALSE))
}

#' @rdname spec_json
#' @export
parse_spec <- function(text) {
  text <- paste(text, collapse = "\n")
  definition <- tryCatch(
    # text only: fromJSON() would read a short string as a file or a URL
    jsonlite::parse_json(text, simplifyVector = FALSE),
    error = function(e) {
      stop(ergmkit_error("model spec: invalid JSON: ", conditionMessage(e)))
    }
  )
  # the engine checks the spec's shape before its attributes are read here
  spec <- new_spec(definition, list(), text)
  for (attribute in definition$attributes) {
    if (!isTRUE(attribute$numeric)) {
      spec$levels[[attribute$name]] <- unlist(attribute$levels)
    }
  }
  spec
}

#' Coefficients of a spec's statistics
#'
#' Maps a fit's coefficients onto a spec's statistics: by name, the
#' statistics the fit dropped getting 0; or in order, when `coef` has no names
#' and one value per statistic. Names are ergm's, `offset()` stripped; a
#' number in a name (a level, `absdiff`'s `pow`, `degrange`'s `from`) may be
#' written either way R writes it, `1e-04` or `0.0001`, whatever the `scipen`
#' of the session that named it. Coefficients must be integer or double
#' values without an explicit class.
#'
#' @inheritParams spec_json
#' @param coef The coefficients, e.g. `coef(fit)`.
#' @return The coefficient vector, one per statistic, named. An
#'   `ergmkit_error` if a name matches no statistic, or several, or two
#'   coefficients match one statistic.
#' @export
spec_coefs <- function(spec, coef) {
  if (is.object(coef) || !is.numeric(coef)) {
    stop(ergmkit_error("`coef` must be numbers, got ", class(coef)[1]))
  }
  coefs <- stats::setNames(numeric(length(spec$names)), spec$names)
  coefs[spec_coef_index(spec, coef)] <- coef
  coefs
}

#' Positions of coefficients among a spec's statistics
#'
#' Where [spec_coefs()] puts each coefficient: by name, or in order when
#' `coef` has no names. For a caller that maps coefficients at every step
#' (they change, their names do not): compute the positions once, then
#' `full[index] <- coef`.
#'
#' @inheritParams spec_coefs
#' @return The 1-based positions, one per coefficient.
#' @export
spec_coef_index <- function(spec, coef) {
  if (is.null(names(coef))) {
    if (length(coef) != length(spec$names)) {
      stop(ergmkit_error(
        length(coef), " unnamed coefficients for ", length(spec$names),
        " statistics"
      ))
    }
    return(seq_along(coef))
  }
  spellings <- statistic_spellings(spec$definition, spec$levels)
  statistic_of_spelling <- rep(seq_along(spellings), lengths(spellings))
  spelled <- unlist(spellings)
  if (anyNA(names(coef))) {
    stop(ergmkit_error(
      "coefficient ", which(is.na(names(coef)))[1], " has no name (NA)"
    ))
  }
  coef_names <- sub("^offset\\((.*)\\)$", "\\1", names(coef))
  index <- vapply(seq_along(coef_names), function(k) {
    statistics <- unique(
      statistic_of_spelling[which(spelled == coef_names[k])]
    )
    if (length(statistics) != 1) {
      stop(ergmkit_error(
        "coefficient `", names(coef)[k], "` matches ",
        if (length(statistics)) {
          paste0("several statistics: ", toString(spec$names[statistics]))
        } else {
          "no statistic of the spec"
        }
      ))
    }
    statistics
  }, integer(1))
  if (anyDuplicated(index)) {
    statistic <- index[anyDuplicated(index)]
    stop(ergmkit_error(
      "statistic `", spec$names[statistic], "` has two coefficients: ",
      toString(names(coef)[index == statistic])
    ))
  }
  index
}

#' The names of a spec's statistics as ergm writes them, with the other
#' spellings of a fit's names: each number in a name written either way R
#' writes it, whatever `scipen`
#'
#' @param definition The spec, as a list in the crate's format.
#' @param attribute_levels Each categorical attribute's levels, as R values,
#'   by name: a numeric level's spellings come from its value, exact where
#'   its label is rounded.
#' @return A list, per statistic, of its spellings, its name first; its
#'   attribute `term` is each statistic's term.
#' @noRd
statistic_spellings <- function(definition, attribute_levels) {
  labels_by_attribute <- list()
  for (attribute in definition$attributes) {
    if (!isTRUE(attribute$numeric)) {
      labels <- as.character(unlist(attribute$levels))
      values <- attribute_levels[[attribute$name]]
      has_values <- is.numeric(values) && length(values) == length(labels)
      labels_by_attribute[[attribute$name]] <- if (has_values) {
        lapply(seq_along(labels), function(k) {
          unique(c(labels[k], number_spellings(values[k])))
        })
      } else {
        lapply(labels, label_spellings)
      }
    }
  }
  per_level <- function(prefix, attribute) {
    lapply(labels_by_attribute[[attribute]], function(spellings) {
      joined_spellings(prefix, attribute, ".", spellings)
    })
  }
  term_spellings <- function(term) {
    attribute <- term$attr
    switch(term$term,
      edges = list("edges"),
      nodematch = if (isTRUE(term$diff)) {
        per_level("nodematch.", attribute)
      } else {
        list(paste0("nodematch.", attribute))
      },
      nodefactor = per_level("nodefactor.", attribute),
      nodemix = {
        labels <- labels_by_attribute[[attribute]]
        pairs <- which(upper.tri(diag(length(labels)), diag = TRUE), TRUE)
        # a fit whose levels come in another order writes a pair reversed
        lapply(seq_len(nrow(pairs)), function(k) {
          first <- labels[[pairs[k, 1]]]
          second <- labels[[pairs[k, 2]]]
          unique(c(
            joined_spellings("mix.", attribute, ".", first, ".", second),
            joined_spellings("mix.", attribute, ".", second, ".", first)
          ))
        })
      },
      nodecov = list(paste0("nodecov.", attribute)),
      absdiff = {
        pow <- term$pow %||% 1
        powers <- if (pow == 1) "" else number_spellings(pow)
        list(joined_spellings("absdiff", powers, ".", attribute))
      },
      concurrent = list("concurrent"),
      degrange = {
        list(joined_spellings("deg", number_spellings(term$from), "+"))
      },
      isolates = list("isolates")
    )
  }
  per_term <- lapply(definition$terms, term_spellings)
  structure(
    unlist(per_term, recursive = FALSE) %||% list(),
    term = rep(vapply(definition$terms, `[[`, "", "term"), lengths(per_term))
  )
}

#' Every concatenation of one spelling of each part, the first spellings'
#' first
#' @noRd
joined_spellings <- function(...) {
  unique(do.call(paste0, expand.grid(list(...), stringsAsFactors = FALSE)))
}

#' A number as R writes it in this session, then as a double in scientific
#' and in fixed notation: each `scipen` writes one of the two
#' @noRd
number_spellings <- function(x) {
  written_with <- function(scipen) {
    old <- options(scipen = scipen)
    on.exit(options(old))
    as.character(as.numeric(x))
  }
  unique(c(as.character(x), written_with(-9), written_with(999)))
}

#' A level's label, then, if R wrote it from a number, the number's other
#' spellings
#' @noRd
label_spellings <- function(label) {
  value <- suppressWarnings(as.numeric(label))
  if (is.finite(value) && label %in% number_spellings(value)) {
    unique(c(label, number_spellings(value)))
  } else {
    label
  }
}

#' The spec and coefficients of an ergm fit
#'
#' The fit's coefficients are mapped by their names, as by [spec_coefs()],
#' so the map does not depend on the `scipen` of the session that made the
#' fit. The fit's terms, evaluated again in this session, must have the same
#' statistics; their level selections must pick the same levels on
#' `node_attributes` as on the fit's network; and the spec's counts of edges
#' and categories on the fit's network must be the fit's (`nw.stats`): an
#' `ergmkit_error` otherwise (their arguments changed since the fit, or a
#' level selection names a level the fit did not match). The fit's formula
#' and constraints are read as [ergm_spec()] reads them, a proposal named on
#' the constraints' left-hand side included.
#'
#' These checks are all that a fit allows: it keeps its formula, whose
#' arguments are evaluated again in the formula's environment, and not the
#' values they had, such as the levels a selection picked. A selection read
#' from a variable that changed since the fit is seen only when it changes a
#' statistic's name or its count on the fit's network: a pooled
#' `nodematch(levels = )` (one statistic, `nodematch.<attr>`) that now picks
#' other levels with the same count goes unseen. Write such selections as
#' values in the formula, or keep the variables they read unchanged.
#'
#' @param fit An `ergm` object.
#' @param node_attributes The nodes' attributes, as in [ergm_spec()]; by
#'   default those of the fit's network.
#' @return A list of `spec` and `coef` (one per statistic, [spec_coefs()]).
#'   An `ergmkit_error` if the fit's network is directed or bipartite, or has
#'   an edge in a dyad that a `blocks()` constraint fixes (the error names
#'   the constraint and the edge), whatever `node_attributes`; if a `blocks()`
#'   constraint selects other level pairs on `node_attributes` than on the
#'   fit's network; or if, evaluated now, the constraints fix another number
#'   of dyads than the fit did (their arguments changed since the fit). The
#'   fit records no more than that number: a change of arguments that fixes
#'   as many dyads cannot be seen.
#' @export
from_ergm <- function(fit, node_attributes = NULL) {
  # both structures first: no term or proposal is evaluated for a malformed one
  check_model_formula(fit$formula)
  check_constraints_formula(fit$constraints)
  constraints <- frozen_constraints(fit$constraints)
  check_fitted_network(fit, constraints, node_attributes)
  spec <- ergm_spec(
    fit$formula, node_attributes %||% fit$network, constraints
  )
  list(spec = spec, coef = spec_coefs(spec, fitted_coefs(fit, spec)))
}

#' A fit's coefficients, checked against its terms evaluated in this session:
#' their names must map onto the same statistics of `spec`
#'
#' @param fit An `ergm` object.
#' @param spec The fit's `ergmkit_spec`.
#' @noRd
fitted_coefs <- function(fit, spec) {
  coef <- stats::coef(fit)
  fitted_index <- spec_coef_index(spec, coef)
  rebuilt_names <- tryCatch(
    ergm::param_names(
      ergm::ergm_model(fit$formula, fit$network),
      canonical = FALSE
    ),
    error = function(e) {
      stop(ergmkit_error(
        "the fit's terms cannot be evaluated now (", conditionMessage(e),
        "): their arguments changed since the fit?"
      ))
    }
  )
  rebuilt_index <- tryCatch(
    spec_coef_index(
      spec, stats::setNames(seq_along(rebuilt_names), rebuilt_names)
    ),
    ergmkit_error = function(e) NULL
  )
  if (is.null(rebuilt_index) || !setequal(rebuilt_index, fitted_index)) {
    stop(ergmkit_error(
      "the fit's coefficients (", toString(names(coef)), ") are not the ",
      "statistics of its terms evaluated now (", toString(rebuilt_names),
      "): their arguments changed since the fit?"
    ))
  }
  check_fitted_selections(fit, spec)
  check_fitted_statistics(fit, spec)
  coef
}

#' Stops unless the fit's level selections pick the same levels on the
#' spec's attributes as on the fit's network: a selection by position moves
#' when given other levels
#'
#' @param fit An `ergm` object.
#' @param spec The fit's `ergmkit_spec`.
#' @noRd
check_fitted_selections <- function(fit, spec) {
  fitted_spec <- ergm_spec(fit$formula, fit$network)
  selections <- function(definition) lapply(definition$terms, `[[`, "levels")
  fitted_selections <- selections(fitted_spec$definition)
  if (!identical(selections(spec$definition), fitted_selections)) {
    stop(ergmkit_error(
      "a level selection picks other levels on `node_attributes` than on ",
      "the fit's network: give attributes with the fit's levels"
    ))
  }
}

#' Stops unless the spec's counts of edges and categories on the fit's
#' network are the fit's own (`nw.stats`): a level selection, or an argument
#' evaluated now, must count what the fit counted
#'
#' @param fit An `ergm` object.
#' @param spec The fit's `ergmkit_spec`.
#' @noRd
check_fitted_statistics <- function(fit, spec) {
  fitted_statistics <- fit$nw.stats
  if (!is.numeric(fitted_statistics) || is.null(names(fitted_statistics))) {
    return(invisible())
  }
  index <- spec_coef_index(spec, fitted_statistics)
  # whole counts, compared exactly; numeric terms' sums round
  counting_terms <- c("edges", "nodematch", "nodefactor", "nodemix")
  statistic_terms <- attr(
    statistic_spellings(spec$definition, spec$levels), "term"
  )
  is_compared <- statistic_terms[index] %in% counting_terms
  network <- fit$network
  # on an empty network, a dyad-independent statistic sums over the edges
  edge_changes <- change_stats(
    spec, node_attribute_list(network), NULL,
    network::network.size(network), network::as.edgelist(network)
  )
  counted <- unname(colSums(edge_changes)[index[is_compared]])
  fitted <- fitted_statistics[is_compared]
  is_same <- counted == unname(fitted)
  if (!all(is_same)) {
    stop(ergmkit_error(
      "the spec counts other statistics on the fit's network than the fit: ",
      toString(paste0(
        names(fitted)[!is_same], " ", fitted[!is_same], " in the fit, ",
        counted[!is_same], " here"
      )),
      " (a level selection ergm did not match, or arguments changed since ",
      "the fit?)"
    ))
  }
}

#' Change statistics
#'
#' For each dyad, the spec's statistics with the dyad as an edge minus
#' without it, on the network of `edgelist`: what the engine's sampler uses,
#' to check against ergm.
#'
#' @inheritParams spec_json
#' @inheritParams simulate_stergm
#' @param n_nodes The number of nodes: one whole number from 0 to 2147483647.
#' @param dyads A two-column matrix of node pairs, whole numbers.
#' @return A matrix, one row per dyad and one column per statistic: a spec
#'   without terms gives as many rows as dyads and no column, and no dyads
#'   give no row.
#' @export
change_stats <- function(spec, node_attributes, edgelist, n_nodes, dyads) {
  columns <- spec_columns(spec, node_attributes)
  change <- engine_value(.Call(
    wrap__rs_change_stats, n_nodes, node_pairs(edgelist, "edgelist"),
    spec$json, columns$values, columns$levels, columns$number_labels,
    node_pairs(dyads, "dyads")
  ))
  # both dimensions given: a spec without terms still has one row per dyad
  matrix(
    change,
    nrow = if (is.null(dyads)) 0L else nrow(dyads), ncol = length(spec$names),
    byrow = TRUE, dimnames = list(NULL, spec$names)
  )
}

#' The attributes a spec reads, in its order: `values`, their vectors in
#' `node_attributes` (`selected_attributes()`, coded on the Rust side, by the
#' rule [spec_json()] states), `levels`, each categorical one's levels
#' (`NULL` for a numeric one), and `number_labels`, each one's
#' `number_labels_for()`. Empty lists for no spec.
#' @noRd
spec_columns <- function(spec, node_attributes) {
  # checked here: a spec that reads no attribute selects none
  node_attributes <- utf8_named_attributes(node_attributes)
  attribute_specs <- spec$definition$attributes
  attribute_values <- selected_attributes(
    node_attributes, vapply(attribute_specs, `[[`, "", "name")
  )
  attribute_levels <- lapply(attribute_specs, function(attribute) {
    if (!isTRUE(attribute$numeric)) spec$levels[[attribute$name]]
  })
  list(
    values = attribute_values, levels = attribute_levels,
    number_labels = Map(number_labels_for, attribute_values, attribute_levels)
  )
}

#' The vectors of the attributes `attribute_names`, selected by the text of
#' their names, with their strings in UTF-8 (`utf8_values()`): `NULL` for one
#' not given. Compilation, change statistics and syncs all select this way.
#'
#' @param node_attributes The nodes' attributes, their names in UTF-8
#'   (`utf8_named_attributes()`).
#' @param attribute_names The names of the attributes to select.
#' @noRd
selected_attributes <- function(node_attributes, attribute_names) {
  lapply(attribute_names, function(name) {
    utf8_values(node_attributes[[name]], name)
  })
}

#' Whether R runs on Windows, where the engine matches numbers to labels by
#' R's own text of them (`number_labels_for()`)
#' @noRd
is_windows <- function() {
  identical(.Platform$OS.type, "windows")
}

#' The labels R writes for the distinct numbers of an attribute's values, by
#' which the engine matches them to the attribute's labels on Windows: R's
#' printf there writes large numbers with other digits than the exact ones,
#' the engine's elsewhere. They are written here, before the native call, so
#' that the engine runs no R code
#'
#' @param values An attribute's values.
#' @param levels Its levels: labels, numbers, or `NULL` for a numeric one.
#' @return The list of `number_labels()`, or `NULL` elsewhere than on Windows,
#'   for levels that are not labels, and for values that are not numbers or
#'   logicals.
#' @noRd
number_labels_for <- function(values, levels) {
  is_number <- typeof(values) %in% c("double", "integer", "logical") &&
    !is.factor(values)
  if (!is_windows() || !is.character(levels) || !is_number) {
    return(NULL)
  }
  numbers <- unique(as.double(unclass(values)))
  number_labels(numbers[!is.na(numbers)])
}

#' An attribute's values with their strings, or a factor's labels, in UTF-8
#' (`utf8_strings()`), as the spec's labels are: the Rust side compares their
#' bytes. A missing string stays missing, and nothing is copied when no string
#' changes.
#'
#' @param values An attribute's values.
#' @param name The attribute's name, for the errors.
#' @noRd
utf8_values <- function(values, name) {
  if (is.character(values)) {
    return(utf8_strings(values, function(k) {
      paste0("attribute `", name, "`: the value of node ", k)
    }))
  }
  labels <- attr(values, "levels")
  if (is.factor(values) && is.character(labels)) {
    converted <- utf8_strings(labels, function(k) {
      paste0("attribute `", name, "`: factor label ", k)
    })
    # by encoding: identical() takes one text in two encodings as equal
    if (!identical(Encoding(labels), Encoding(converted))) {
      attr(values, "levels") <- converted
    }
  }
  values
}

#' Strings converted to UTF-8 from their declared encoding (`enc2utf8()`,
#' which copies them only if one changes). An `ergmkit_error` for a string
#' marked "bytes", which declares no encoding, or not valid UTF-8 once
#' converted: the Rust side reads strings as UTF-8, unchecked.
#'
#' @param strings A character vector.
#' @param describe A function of a string's position that names it, for the
#'   errors.
#' @noRd
utf8_strings <- function(strings, describe) {
  is_bytes <- Encoding(strings) == "bytes"
  if (any(is_bytes)) {
    stop(ergmkit_error(
      describe(which(is_bytes)[1]), " is marked \"bytes\": its encoding is ",
      "unknown"
    ))
  }
  converted <- enc2utf8(strings)
  is_valid <- validUTF8(converted)
  if (!all(is_valid)) {
    stop(ergmkit_error(describe(which(!is_valid)[1]), " is not valid UTF-8"))
  }
  converted
}
