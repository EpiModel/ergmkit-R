## Compiled STERGMs kept from step to step (experiment). A simulation compiles
## its model once; between steps it passes what changed: coefficients, the
## codes of the nodes whose attributes changed, departures and arrivals, and
## the network. The chains are those of simulate_stergm() for the same inputs
## and seeds.

#' Compile a STERGM, kept from step to step
#'
#' Compiles the model once for a simulation: the toggles are then scored from
#' precomputed parts (a constant, a value per node, a table over pairs of node
#' types) and the remaining terms, and the parts are updated in place as the
#' coefficients, the attributes and the population change. What is fixed: the
#' terms, the attributes and their levels, and which coefficients are -Inf.
#'
#' @inheritParams simulate_stergm
#' @return An `ergmkit_compiled`: an external pointer to the compiled model
#'   (`ptr`, invalid in a new R session) and its specs.
#' @export
compile_stergm <- function(el, n, formation, persistence = NULL, coef_form, coef_pers = NULL, attrs,
                           control = stergm_control()) {
  el <- el %||% matrix(0L, 0, 2)
  ptr <- .Call(wrap__rs_compile, as.integer(n), as.integer(el[, 1]), as.integer(el[, 2]),
               formation$json, as.numeric(coef_form), encode_attrs(formation, attrs),
               if (is.null(persistence)) "" else persistence$json, as.numeric(coef_pers %||% numeric()),
               if (is.null(persistence)) list() else encode_attrs(persistence, attrs), as.numeric(control))
  structure(list(ptr = ptr, formation = formation, persistence = persistence), class = "ergmkit_compiled")
}

#' Update a compiled STERGM
#'
#' `compiled_set_coefs()`: new coefficients, one per statistic of each spec
#' ([spec_coefs()]); only the parts whose coefficients changed are recomputed.
#' `compiled_set_attr()`: new values of an attribute for some nodes (1-based),
#' or for every node. `compiled_rebuild()`: departures, arrivals and the
#' network, in one rebuild.
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]).
#' @param coef_form,coef_pers The coefficients.
#' @param name An attribute's name.
#' @param values Its new values, for `nodes`.
#' @param nodes The nodes (1-based); `NULL` for every node.
#' @param deleted The departed nodes (1-based ids, before the departures).
#' @param added The arrivals' attributes: a named list, one vector per
#'   attribute of the specs.
#' @param el The network on the new population: a two-column matrix of node
#'   ids, or `NULL`.
#' @param n The new population's size.
#' @return `model`, invisibly (it is updated in place).
#' @export
compiled_set_coefs <- function(model, coef_form, coef_pers = NULL) {
  .Call(wrap__rs_compiled_set_coefs, model$ptr, as.numeric(coef_form), as.numeric(coef_pers %||% numeric()))
  invisible(model)
}

#' @rdname compiled_set_coefs
#' @export
compiled_set_attr <- function(model, name, values, nodes = NULL) {
  spec <- spec_reading(model, name)
  a <- Find(function(a) a$name == name, spec$spec$attributes)
  if (isTRUE(a$numeric)) {
    .Call(wrap__rs_compiled_set_values, model$ptr, name, as.numeric(values))
  } else {
    nodes <- nodes %||% seq_along(values)
    .Call(wrap__rs_compiled_set_codes, model$ptr, name, as.integer(nodes), code_values(spec, name, values))
  }
  invisible(model)
}

#' @rdname compiled_set_coefs
#' @export
compiled_rebuild <- function(model, deleted, added, el, n) {
  el <- el %||% matrix(0L, 0, 2)
  names <- unique(unlist(lapply(c(model$formation$spec$attributes, model$persistence$spec$attributes), `[[`, "name")))
  coded <- lapply(stats::setNames(nm = names), function(a) {
    spec <- spec_reading(model, a)
    if (isTRUE(Find(function(x) x$name == a, spec$spec$attributes)$numeric)) as.numeric(added[[a]])
    else code_values(spec, a, added[[a]])
  })
  .Call(wrap__rs_compiled_rebuild, model$ptr, as.integer(deleted), coded, as.integer(n), as.integer(el[, 1]),
        as.integer(el[, 2]))
  invisible(model)
}

#' Time steps of a compiled STERGM
#'
#' @param model An `ergmkit_compiled`.
#' @param nsteps The number of time steps.
#' @param seed `NULL` to seed the engine from R's generator, or a number.
#' @return The edges after the steps, a sorted two-column matrix, with the
#'   number of MH proposals of each step as attribute `n_mh`.
#' @export
compiled_step <- function(model, nsteps = 1L, seed = NULL) {
  out <- .Call(wrap__rs_compiled_step, model$ptr, as.integer(nsteps), engine_seed(seed))
  structure(cbind(out$tails, out$heads), n_mh = out$n_mh)
}

#' The state of a compiled STERGM
#'
#' @param model An `ergmkit_compiled`.
#' @return A list of `n_nodes`, `n_edges`, `types_formation` and
#'   `types_persistence` (the node types of the tables, 0 for none); an error if
#'   the pointer is invalid (the model was saved and restored: compile it again).
#' @export
compiled_info <- function(model) .Call(wrap__rs_compiled_info, model$ptr)

#' @export
print.ergmkit_compiled <- function(x, ...) {
  info <- tryCatch(compiled_info(x), error = function(e) NULL)
  if (is.null(info)) {
    cat("ergmkit compiled STERGM (invalid pointer: compile it again in this session)\n")
  } else {
    cat(sprintf("ergmkit compiled STERGM: %d nodes, %d edges; node types %d (formation), %d (persistence)\n",
                info$n_nodes, info$n_edges, info$types_formation, info$types_persistence))
  }
  invisible(x)
}

#' The spec of a compiled model that reads attribute `name`
#' @noRd
spec_reading <- function(model, name) {
  for (spec in list(model$formation, model$persistence)) {
    if (!is.null(spec) && any(vapply(spec$spec$attributes, `[[`, "", "name") == name)) return(spec)
  }
  stop("attribute `", name, "` is not read by the model", call. = FALSE)
}

#' 0-based codes of `values` among the levels of attribute `name` in `spec`
#' @noRd
code_values <- function(spec, name, values) {
  v <- spec$values[[name]]
  if (is.character(v) && !is.character(values)) values <- as.character(values)
  match(values, v) - 1L
}
