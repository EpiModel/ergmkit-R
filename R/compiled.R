#' Compile a STERGM, kept from step to step
#'
#' Compiles the model once for a simulation, to step it ([compiled_step()])
#' and bring it, between steps, to the population, network, coefficients and
#' control now ([compiled_sync()], [compiled_set_coefs()],
#' [compiled_set_control()]). What is fixed at compilation: the terms, the
#' attributes and their levels, the sampler, and which coefficients are -Inf.
#'
#' The same inputs and seed give the same draws: from [simulate_stergm()],
#' from a model compiled on these inputs, and from a kept model synced to them
#' ([compiled_sync()]). The order of the edgelist's rows is one of these
#' inputs, as the draws of tergm's chain and of the separable step depend on
#' the order of the network's edges. A kept model steps on with the network in
#' its own order, whereas [compiled_step()] returns the edges sorted: a model
#' compiled, or synced, from those edges, as after a restart, is the same model
#' on the same network, but a seed may give it other draws than the kept model
#' stepping on without a sync.
#'
#' @inheritParams simulate_stergm
#' @return An `ergmkit_compiled`: an external pointer to the compiled model
#'   (`pointer`, invalid in a new R session) and its specs (`formation`,
#'   `persistence`).
#' @seealso How a compiled model steps and what it keeps:
#'   `r wiki_link("The time step", "05-Time-step.md")`, in ergmkit's wiki.
#' @export
compile_stergm <- function(edgelist, n_nodes, formation, persistence = NULL,
                           coef_formation, coef_persistence = NULL,
                           node_attributes, control = stergm_control()) {
  formation_columns <- spec_columns(formation, node_attributes)
  persistence_columns <- spec_columns(persistence, node_attributes)
  pointer <- engine_value(.Call(
    wrap__rs_compile, n_nodes, node_pairs(edgelist, "edgelist"),
    formation$json, coef_formation,
    formation_columns$values, formation_columns$levels,
    formation_columns$number_labels,
    persistence$json,
    coef_persistence,
    persistence_columns$values, persistence_columns$levels,
    persistence_columns$number_labels,
    engine_json(engine_control(control))
  ))
  structure(
    list(pointer = pointer, formation = formation, persistence = persistence),
    class = "ergmkit_compiled"
  )
}

#' Bring a compiled STERGM to the population and network now
#'
#' One call per time step, with the whole population: the model takes its
#' nodes, their attributes and the network as they are now, in any order, and
#' keeps its coefficients and control. The work is in Rust. In R, the
#' attributes the specs read are first taken by the text of their names, as
#' [compile_stergm()] takes them, and their strings put in UTF-8 (`enc2utf8()`,
#' which copies a vector only when one of its strings is in another encoding).
#'
#' @inheritParams compiled_step
#' @param n_nodes The number of nodes now: one whole number from 2 to
#'   2147483647.
#' @param node_attributes The nodes' attributes now: a named list with every
#'   attribute of the specs, raw values (as for [ergm_spec()]), one per node.
#'   On Windows, numbers matched against labels ([spec_json()]) are written by
#'   R, once per distinct number.
#' @param edgelist The network now: a two-column matrix of 1-based positions
#'   (row k of `node_attributes`), whole numbers; or `NULL`. The network takes
#'   its rows in their order ([compile_stergm()] says how that order bears on
#'   seeded draws); R copies its two columns into one vector.
#' @return `model`, invisibly (it is updated in place). An `ergmkit_error`
#'   if `n_nodes` is not one whole number, or is under 2; an attribute is
#'   missing, given twice (two names of one text, whatever their encodings)
#'   or does not have `n_nodes` values; a name, or a string or factor label of
#'   an attribute the specs read, is marked `"bytes"` (its encoding unknown)
#'   or is not valid UTF-8; a numeric attribute is a factor; a value of a
#'   categorical attribute is outside the levels the model was compiled with
#'   (the error names the attribute, the node and the value: it has no
#'   coefficient in the model); or `edgelist` is not a two-column matrix of
#'   numbers, or an edge is not two distinct whole numbers among the nodes, or
#'   is given twice. A refused sync leaves the model as it was.
#' @export
compiled_sync <- function(model, n_nodes, node_attributes, edgelist) {
  node_attributes <- utf8_named_attributes(node_attributes)
  number_labels <- NULL
  if (is.list(node_attributes)) {
    attribute_names <- unique(c(
      vapply(model$formation$definition$attributes, `[[`, "", "name"),
      vapply(model$persistence$definition$attributes, `[[`, "", "name")
    ))
    # named as in the specs, in UTF-8: the engine looks names up by bytes; one
    # not given is left out, for the engine's error naming it
    node_attributes <- Filter(Negate(is.null), stats::setNames(
      selected_attributes(node_attributes, attribute_names),
      enc2utf8(attribute_names)
    ))
    # the engine codes with persistence's levels an attribute both specs read
    levels_of <- c(model$persistence$levels, model$formation$levels)
    number_labels <- Map(function(values, name) {
      number_labels_for(values, levels_of[[name]])
    }, node_attributes, names(node_attributes))
  }
  engine_value(.Call(
    wrap__rs_compiled_sync, model$pointer, n_nodes, node_attributes,
    number_labels, node_pairs(edgelist, "edgelist")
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
    wrap__rs_compiled_set_coefs, model$pointer, coef_formation,
    coef_persistence
  ))
  invisible(model)
}

#' Time steps of a compiled STERGM
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]).
#' @inheritParams simulate_stergm
#' @return The edges after the steps, a sorted two-column matrix (not the
#'   order the model keeps them in: see [compile_stergm()] on seeded draws),
#'   with the number of MH proposals of each step as attribute `n_proposals`:
#'   integers, or doubles, all together, if a step has more than 2147483647.
#'   A step by thinning (an exact draw, or a separable step's formation) whose
#'   rate of candidates overflows, the coefficients too large for the nodes, is
#'   an `ergmkit_error` naming the step: that step changes nothing, the steps
#'   before it are kept.
#' @export
compiled_step <- function(model, n_steps = 1L, seed = NULL) {
  stepped <- engine_value(.Call(
    wrap__rs_compiled_step, model$pointer, n_steps,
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
#' @return A `summary.ergmkit_compiled`, a list of `n_nodes`, `n_edges`
#'   (integers, or a double above 2147483647), `n_types_formation` and
#'   `n_types_persistence` (the numbers of node types of the tables, 0 for
#'   none), and the model's sampler: `sampler`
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
  # counts above the largest R integer are doubles: print them whole
  whole_text <- function(count) format(count, scientific = FALSE, trim = TRUE)
  cat(sprintf(
    paste(
      "ergmkit compiled STERGM: %s nodes, %s edges;",
      "node types %d (formation), %d (persistence)\n"
    ),
    whole_text(x$n_nodes), whole_text(x$n_edges),
    x$n_types_formation, x$n_types_persistence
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
