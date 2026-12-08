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
#'   and `isolates`, each possibly in `offset()`. `concurrent`, `degrange` and
#'   `isolates` are dyad-dependent; the others, and blocks, are
#'   dyad-independent.
#' - **Attributes:** named by a string, or by a one-variable formula
#'   (`~race`).
#' - **Level selections:** `levels`, `levels2` and `base` keep every level in
#'   the spec; the statistics they drop get coefficient 0.
#' - **Constraints:** `blocks(attr, levels, levels2)`, as structural zeros. In
#'   a STERGM step they are -Inf terms, so blocked dyads are proposed and
#'   rejected where tergm's proposal skips them: the same target, other
#'   dynamics within a step.
#' - **Networks:** undirected, not bipartite.
#'
#' Any other term, argument or constraint is an error that names it.
#'
#' @param formula An ergm formula; its left-hand side, if any, is ignored.
#' @param node_attributes The nodes' attributes: a named list, a data frame,
#'   or a `network` or `networkLite` object. Each is numbers: an integer,
#'   double or logical vector (`FALSE` and `TRUE` as 0 and 1); strings and
#'   factors are refused, to be recoded as integers. They give the levels of
#'   each categorical attribute: its sorted unique values, as ergm takes
#'   them. Give the fit's network ([from_ergm()] does): the levels are then
#'   the fit's, and a compiled model refuses a value outside them, with an
#'   error naming it, rather than simulating a level that has no coefficient.
#'   ergm names a logical attribute's levels `FALSE` and `TRUE`, ergmkit 0
#'   and 1: recode it as integers before fitting to map coefficients by name.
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
#'   race = rep(1:3, 20), age = 20 + 1:60 %% 30
#' )
#' spec <- ergm_spec(
#'   ~ edges + nodefactor("race") + absdiff("age"), node_attributes
#' )
#' spec$names
#' @export
ergm_spec <- function(formula, node_attributes, constraints = NULL) {
  node_attributes <- node_attribute_list(node_attributes)
  env <- environment(formula) %||% parent.frame()
  attribute_levels <- list()
  attribute_values <- function(name) {
    values <- node_attributes[[name]]
    if (is.null(values)) {
      stop(ergmkit_error(
        "attribute `", name, "` is not among the nodes' attributes"
      ))
    }
    if (!is_numbers(values)) stop(not_numbers_error(name))
    values
  }
  levels_of <- function(name) {
    if (is.null(attribute_levels[[name]])) {
      values <- attribute_values(name)
      if (anyNA(values)) {
        stop(ergmkit_error("attribute `", name, "` has missing values"))
      }
      attribute_levels[[name]] <<- sort(unique(as_numbers(values)))
    }
    attribute_levels[[name]]
  }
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
      attribute_values(name)
      list(name = name, numeric = TRUE)
    } else {
      list(name = name, levels = as.list(as.character(levels_of(name))))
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
  new_spec(definition, attribute_levels[categorical])
}

#' Whether an attribute's values are numbers: integers, doubles, or logicals
#' (0 and 1); not strings or factors
#' @noRd
is_numbers <- function(values) {
  is.numeric(values) || is.logical(values)
}

#' An attribute's values as numbers: logicals as the integers 0 and 1
#' @noRd
as_numbers <- function(values) {
  if (is.logical(values)) as.integer(values) else values
}

#' The error of an attribute given as something other than numbers
#' @noRd
not_numbers_error <- function(name) {
  ergmkit_error(
    "attribute `", name, "`: not numbers; attributes are integer, double or ",
    "logical vectors (recode strings and factors as integers)"
  )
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
  definition <- jsonlite::fromJSON(text, simplifyVector = FALSE)
  attribute_levels <- list()
  for (attribute in definition$attributes) {
    if (!isTRUE(attribute$numeric)) {
      labels <- unlist(attribute$levels)
      level_values <- suppressWarnings(as.numeric(labels))
      integer_text <- suppressWarnings(as.character(as.integer(level_values)))
      # R's text for each number, as a double or an integer: ergm_spec()
      # writes 100000L as "100000" and 1e5 as "1e+05"
      is_written_by_r <- labels == as.character(level_values) |
        (!is.na(integer_text) & labels == integer_text)
      is_refused <- is.na(level_values) | !is_written_by_r
      if (any(is_refused)) {
        stop(ergmkit_error(
          "attribute `", attribute$name, "`: levels ",
          paste0("\"", labels[is_refused], "\"", collapse = ", "),
          " are not numbers as R writes them; ergmkit codes nodes by number"
        ))
      }
      # "100000" and "1e+05" are both R's text for one number
      repeated <- level_values %in% level_values[duplicated(level_values)]
      if (any(repeated)) {
        stop(ergmkit_error(
          "attribute `", attribute$name, "`: levels ",
          paste0("\"", labels[repeated], "\"", collapse = ", "),
          " are the same number"
        ))
      }
      attribute_levels[[attribute$name]] <- level_values
    }
  }
  new_spec(definition, attribute_levels, text)
}

#' Coefficients of a spec's statistics
#'
#' Maps a fit's coefficients onto a spec's statistics: by name (ergm's names,
#' `offset()` stripped), the statistics the fit dropped getting 0; or in
#' order, when `coef` has no names and one value per statistic.
#'
#' @inheritParams spec_json
#' @param coef The coefficients, e.g. `coef(fit)` or a netest's `coef.form`.
#' @return The coefficient vector, one per statistic, named.
#' @export
spec_coefs <- function(spec, coef) {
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
#' @export
from_ergm <- function(fit, node_attributes = NULL) {
  spec <- ergm_spec(
    fit$formula, node_attributes %||% fit$network, fit$constraints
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
#' @param dyads A two-column matrix of node pairs.
#' @return A matrix, one row per dyad and one column per statistic.
#' @export
change_stats <- function(spec, node_attributes, edgelist, n_nodes, dyads) {
  columns <- spec_columns(spec, node_attributes)
  change <- engine_value(.Call(
    wrap__rs_change_stats, as.integer(n_nodes), node_pairs(edgelist),
    spec$json, columns$values, columns$levels, node_pairs(dyads)
  ))
  matrix(
    change,
    nrow = nrow(dyads), byrow = TRUE, dimnames = list(NULL, spec$names)
  )
}

#' The attributes a spec reads, in its order: `values`, their vectors in
#' `node_attributes` (coded on the Rust side, by value), and
#' `levels`, each categorical one's levels (`NULL` for a numeric one). Empty
#' lists for no spec.
#' @noRd
spec_columns <- function(spec, node_attributes) {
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
