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
#'   cannot be longer than the levels, and labels must match existing levels.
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
#' Any other term, argument or constraint is an error that names it.
#'
#' @param formula An ergm formula; its left-hand side, if any, is ignored.
#' @param node_attributes The nodes' attributes: a named list, a data frame,
#'   or a `network` or `networkLite` object. They give the levels of each
#'   categorical attribute: its sorted unique values, as ergm takes them. Give
#'   the fit's network ([from_ergm()] does): the levels are then the fit's,
#'   and a compiled model refuses a value outside them, with an error naming
#'   it, rather than simulating a level that has no coefficient. A numeric
#'   term reads numbers or logicals, as ergm does, never a factor's codes.
#'   Each name once.
#' @param constraints `NULL` or `~.` for none, or a formula of `blocks()`
#'   terms.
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

#' An `ergmkit_spec`, with ergm's names of its statistics (from the engine)
#'
#' @param definition The spec, as a list in the crate's format.
#' @param attribute_levels Each categorical attribute's levels, as R values,
#'   by name.
#' @param json The definition as JSON, or `NULL` to write it.
#' @noRd
new_spec <- function(definition, attribute_levels, json = NULL) {
  json <- json %||% as.character(
    jsonlite::toJSON(definition, auto_unbox = TRUE, digits = NA)
  )
  structure(
    list(
      definition = definition,
      json = json,
      names = engine_value(.Call(wrap__rs_spec_names, json)),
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
#' A categorical attribute's levels are saved as their text, as R writes them
#' (`as.character()`, 15 significant digits), a number's with `.` as decimal
#' mark whatever `OutDec`, and no padding. A spec read back matches a
#' number to the level written as R writes that number, in fixed or in
#' scientific notation (`0.0001` or `1e-04`), and refuses a number that two
#' levels write.
#'
#' @inherit ergm_spec seealso
#' @param spec An `ergmkit_spec` ([ergm_spec()]).
#' @param file A path: to write to (`NULL` to return the text), or to read
#'   from.
#' @param text JSON text: one string, or lines.
#' @return `spec_json()`: the JSON text (invisibly when written to `file`).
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
    jsonlite::fromJSON(text, simplifyVector = FALSE),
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
#' Maps a fit's coefficients onto a spec's statistics: by name (ergm's names,
#' `offset()` stripped), the statistics the fit dropped getting 0; or in
#' order, when `coef` has no names and one value per statistic. Coefficients
#' must be integer or double values without an explicit class.
#'
#' @inheritParams spec_json
#' @param coef The coefficients, e.g. `coef(fit)` or a netest's `coef.form`.
#' @return The coefficient vector, one per statistic, named.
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
  engine_value(.Call(wrap__rs_coef_index, spec$json, names(coef)))
}

#' The spec and coefficients of an ergm fit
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
  constraints <- frozen_constraints(fit$constraints)
  check_fitted_network(fit, constraints, node_attributes)
  spec <- ergm_spec(
    fit$formula, node_attributes %||% fit$network, constraints
  )
  list(spec = spec, coef = spec_coefs(spec, stats::coef(fit)))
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
    spec$json, columns$values, columns$levels, node_pairs(dyads, "dyads")
  ))
  # both dimensions given: a spec without terms still has one row per dyad
  matrix(
    change,
    nrow = if (is.null(dyads)) 0L else nrow(dyads), ncol = length(spec$names),
    byrow = TRUE, dimnames = list(NULL, spec$names)
  )
}

#' The attributes a spec reads, in its order: `values`, their raw vectors in
#' `node_attributes` (coded on the Rust side, as `match()` would), and
#' `levels`, each categorical one's levels (`NULL` for a numeric one). Empty
#' lists for no spec.
#' @noRd
spec_columns <- function(spec, node_attributes) {
  check_attribute_names(node_attributes)
  attribute_specs <- spec$definition$attributes
  list(
    values = lapply(attribute_specs, function(attribute) {
      node_attributes[[attribute$name]]
    }),
    levels = lapply(attribute_specs, function(attribute) {
      if (!isTRUE(attribute$numeric)) spec$levels[[attribute$name]]
    })
  )
}
