#' Compile a STERGM, kept from step to step
#'
#' Compiles the model once for a simulation, to step it ([compiled_step()])
#' and bring it, between steps, to the population, network, coefficients and
#' control now ([compiled_sync()], [compiled_set_coefs()],
#' [compiled_set_control()]). What is fixed at compilation: the terms, the
#' attributes and their levels, the sampler, and which coefficients are -Inf.
#' A kept model runs the chains of [simulate_stergm()] for the same inputs and
#' seeds.
#'
#' @inheritParams simulate_stergm
#' @param ids The nodes' ids, for [compiled_sync()]: numbers, one per node.
#' @return An `ergmkit_compiled`: an external pointer to the compiled model
#'   (`pointer`, invalid in a new R session) and its specs (`formation`,
#'   `persistence`).
#' @seealso How a compiled model steps and what it keeps:
#'   `r wiki_link("The time step", "5-Time-step.md")`, in ergmkit's wiki.
#' @export
compile_stergm <- function(edgelist, n_nodes, formation, persistence = NULL,
                           coef_formation, coef_persistence = NULL,
                           node_attributes, control = stergm_control(),
                           ids = seq_len(n_nodes)) {
  formation_columns <- spec_columns(formation, node_attributes)
  persistence_columns <- spec_columns(persistence, node_attributes)
  pointer <- engine_value(.Call(
    wrap__rs_compile, as.integer(n_nodes), node_pairs(edgelist),
    formation$json, as.numeric(coef_formation),
    formation_columns$values, formation_columns$levels,
    persistence$json,
    if (!is.null(coef_persistence)) as.numeric(coef_persistence),
    persistence_columns$values, persistence_columns$levels,
    engine_json(engine_control(control)), ids
  ))
  structure(
    list(pointer = pointer, formation = formation, persistence = persistence),
    class = "ergmkit_compiled"
  )
}

#' Bring a compiled STERGM to the population and network now
#'
#' One call per time step, with the whole state, from which the model finds
#' what changed: `ids` are matched, in order, to those of the last call (or
#' of [compile_stergm()]); the ids not matched departed, those after the last
#' match arrived. The attributes are compared to the model's, the nodes whose
#' values changed updated, and the network is rebuilt from `edgelist`. Nothing
#' here is O(n) in R: the work is in Rust, on R's vectors as they are. Kept
#' nodes are reused when they keep their order, arrivals after them (as
#' EpiModel orders its nodes); in any other order the result is the same, but
#' nodes are rebuilt as arrivals.
#'
#' @inheritParams compiled_step
#' @param ids The nodes' ids now: numbers, one per node.
#' @param node_attributes The nodes' attributes now: a named list with every
#'   attribute of the specs, raw values (as for [ergm_spec()]).
#' @param edgelist The network now: a two-column matrix of 1-based positions
#'   in `ids` (row k of `node_attributes`), not of the ids themselves, as in
#'   tergmLite's edgelists; or `NULL`.
#' @return `model`, invisibly (it is updated in place). A value of a
#'   categorical attribute outside the levels the model was compiled with is
#'   an error naming the attribute, the node and the value: it has no
#'   coefficient in the model.
#' @export
compiled_sync <- function(model, ids, node_attributes, edgelist) {
  engine_value(.Call(
    wrap__rs_compiled_sync, model$pointer, ids, node_attributes,
    node_pairs(edgelist)
  ))
  invisible(model)
}

#' New coefficients for a compiled STERGM
#'
#' One coefficient per statistic of each spec ([spec_coefs()]); only the
#' parts whose coefficients changed are recomputed.
#'
#' @inheritParams compiled_step
#' @inheritParams simulate_stergm
#' @return `model`, invisibly (it is updated in place).
#' @export
compiled_set_coefs <- function(model, coef_formation, coef_persistence = NULL) {
  engine_value(.Call(
    wrap__rs_compiled_set_coefs, model$pointer, as.numeric(coef_formation),
    if (!is.null(coef_persistence)) as.numeric(coef_persistence)
  ))
  invisible(model)
}

#' Time steps of a compiled STERGM
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]).
#' @inheritParams simulate_stergm
#' @return The edges after the steps, a sorted two-column matrix, with the
#'   number of MH proposals of each step as attribute `n_proposals`. A step by
#'   thinning (an exact draw, or a separable step's formation) whose rate of
#'   candidates overflows, the coefficients too large for the nodes, is an
#'   `ergmkit_error` naming the step: that step changes nothing, the steps
#'   before it are kept.
#' @export
compiled_step <- function(model, n_steps = 1L, seed = NULL) {
  stepped <- engine_value(.Call(
    wrap__rs_compiled_step, model$pointer, as.integer(n_steps),
    engine_seed(seed)
  ))
  structure(
    cbind(stepped$tails, stepped$heads),
    n_proposals = stepped$n_proposals
  )
}

#' New controls for a compiled STERGM
#'
#' The number of proposals and tergm's settings can change; the sampler
#' (tergm's chain, the separable step or an exact draw) cannot. It is fixed
#' when the model is compiled, and a control with another sampler is an
#' error, not a switch: compile the model again to change it.
#'
#' @inheritParams compiled_step
#' @param control [stergm_control()], with the model's sampler.
#' @return `model`, invisibly (it is updated in place).
#' @export
compiled_set_control <- function(model, control) {
  engine_value(.Call(
    wrap__rs_compiled_set_control, model$pointer,
    engine_json(engine_control(control))
  ))
  invisible(model)
}

#' The state of a compiled STERGM
#'
#' @param object An `ergmkit_compiled` ([compile_stergm()]).
#' @param ... Unused.
#' @return A `summary.ergmkit_compiled`, a list of `n_nodes`, `n_edges`,
#'   `n_types_formation` and `n_types_persistence` (the numbers of node types
#'   of the tables, 0 for none), and the model's sampler: `sampler`
#'   (`"chain"`, `"separable"`, `"exact: thinning"` or `"exact: types"`),
#'   `stopping_rule` (`"tergm"`, `"per_node"` or `"fixed"`), `per_node` (`NA`
#'   unless `stopping_rule` is `"per_node"`) and `discordance_fraction`. Its
#'   print says the sampler in words. An `ergmkit_error` if the pointer is
#'   invalid (the model was saved and restored: compile it again).
#' @export
summary.ergmkit_compiled <- function(object, ...) {
  engine_summary <- engine_value(.Call(
    wrap__rs_compiled_summary, object$pointer
  ))
  control <- jsonlite::fromJSON(engine_summary$control, simplifyVector = FALSE)
  counts <- c("n_nodes", "n_edges", "n_types_formation", "n_types_persistence")
  structure(
    c(engine_summary[counts], sampler_settings(control)),
    class = "summary.ergmkit_compiled"
  )
}

#' @export
print.summary.ergmkit_compiled <- function(x, ...) {
  cat(sprintf(
    paste(
      "ergmkit compiled STERGM: %d nodes, %d edges;",
      "node types %d (formation), %d (persistence)\n"
    ),
    x$n_nodes, x$n_edges, x$n_types_formation, x$n_types_persistence
  ))
  cat("sampler:", sampler_description(x), "\n")
  invisible(x)
}

#' @export
print.ergmkit_compiled <- function(x, ...) {
  model_summary <- tryCatch(summary(x), ergmkit_error = function(e) NULL)
  if (is.null(model_summary)) {
    cat(paste(
      "ergmkit compiled STERGM",
      "(invalid pointer: compile it again in this session)\n"
    ))
  } else {
    print(model_summary)
  }
  invisible(x)
}
