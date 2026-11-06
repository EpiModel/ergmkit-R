## Compiled STERGMs kept from step to step. A simulation compiles its model
## once; between steps it passes the population and network now
## (compiled_sync(): the model finds what changed) or what changed
## (coefficients, the attributes of some nodes, departures and arrivals, the
## network). Attribute values go to Rust raw, coded there with the levels kept
## at compilation. The chains are those of simulate_stergm() for the same
## inputs and seeds.

#' Compile a STERGM, kept from step to step
#'
#' Compiles the model once for a simulation: the toggles are then scored from
#' precomputed parts (a constant, a value per node, a table over pairs of node
#' types) and the remaining terms, and the parts are updated in place as the
#' coefficients, the attributes and the population change. What is fixed: the
#' terms, the attributes and their levels, and which coefficients are -Inf.
#'
#' @inheritParams simulate_stergm
#' @param ids The nodes' ids, for [compiled_sync()]: numbers, one per node.
#' @return An `ergmkit_compiled`: an external pointer to the compiled model
#'   (`ptr`, invalid in a new R session) and its specs.
#' @export
compile_stergm <- function(el, n, formation, persistence = NULL, coef_form, coef_pers = NULL, attrs,
                           control = stergm_control(), ids = seq_len(n)) {
  el <- el %||% matrix(0L, 0, 2)
  f <- spec_attrs(formation, attrs)
  p <- spec_attrs(persistence, attrs)
  ptr <- rs(.Call(wrap__rs_compile, as.integer(n), as.integer(el[, 1]), as.integer(el[, 2]),
               formation$json, as.numeric(coef_form), f$values, f$levels,
               if (is.null(persistence)) "" else persistence$json, as.numeric(coef_pers %||% numeric()),
               p$values, p$levels, control_values(control), ids))
  structure(list(ptr = ptr, formation = formation, persistence = persistence), class = "ergmkit_compiled")
}

#' Bring a compiled STERGM to the population and network now
#'
#' One call per time step, with the whole state, from which the model finds
#' what changed: `ids` are matched, in order, to those of the last call (or of
#' [compile_stergm()]); the ids not matched departed, those after the last
#' match arrived. The attributes are compared to the model's, the nodes whose
#' values changed updated, and the network is rebuilt from `el`. Nothing here
#' is O(n) in R: the work is in Rust, on R's vectors as they are. Kept nodes are
#' reused when they keep their order, arrivals after them (as EpiModel orders
#' its nodes); in any other order the result is the same, but nodes are
#' rebuilt as arrivals.
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]).
#' @param ids The nodes' ids now: numbers, one per node.
#' @param attrs The nodes' attributes now: a named list with every attribute
#'   of the specs, raw values (as for [ergm_spec()]).
#' @param el The network now: a two-column matrix of 1-based positions in
#'   `ids` (row k of `attrs`), not of the ids themselves, as in tergmLite's
#'   edgelists; or `NULL`.
#' @return `model`, invisibly (it is updated in place). A value of a
#'   categorical attribute outside the levels the model was compiled with is
#'   an error naming the attribute, the node and the value: it has no
#'   coefficient in the model.
#' @export
compiled_sync <- function(model, ids, attrs, el) {
  el <- el %||% matrix(0L, 0, 2)
  rs(.Call(wrap__rs_compiled_sync, model$ptr, ids, attrs, as.integer(el[, 1]), as.integer(el[, 2])))
  invisible(model)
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
  rs(.Call(wrap__rs_compiled_set_coefs, model$ptr, as.numeric(coef_form), as.numeric(coef_pers %||% numeric())))
  invisible(model)
}

#' @rdname compiled_set_coefs
#' @export
compiled_set_attr <- function(model, name, values, nodes = NULL) {
  rs(.Call(wrap__rs_compiled_set_attr, model$ptr, name, values, if (!is.null(nodes)) as.integer(nodes)))
  invisible(model)
}

#' @rdname compiled_set_coefs
#' @export
compiled_rebuild <- function(model, deleted, added, el, n) {
  el <- el %||% matrix(0L, 0, 2)
  rs(.Call(wrap__rs_compiled_rebuild, model$ptr, as.integer(deleted), added, as.integer(n), as.integer(el[, 1]),
        as.integer(el[, 2])))
  invisible(model)
}

#' Time steps of a compiled STERGM
#'
#' @param model An `ergmkit_compiled`.
#' @param nsteps The number of time steps.
#' @param seed `NULL` to seed the engine from R's generator, or a whole number
#'   from 0 to 2^32 - 1; anything else is an error.
#' @return The edges after the steps, a sorted two-column matrix, with the
#'   number of MH proposals of each step as attribute `n_mh`. A step by
#'   thinning (an exact draw, or a separable step's formation) whose rate of
#'   candidates overflows, the coefficients too large for the nodes, is an
#'   `ergmkit_error` naming the step: that step changes nothing, the steps
#'   before it are kept.
#' @export
compiled_step <- function(model, nsteps = 1L, seed = NULL) {
  out <- rs(.Call(wrap__rs_compiled_step, model$ptr, as.integer(nsteps), engine_seed(seed)))
  structure(cbind(out$tails, out$heads), n_mh = out$n_mh)
}

#' The state of a compiled STERGM
#'
#' @param model An `ergmkit_compiled`.
#' @return A list of `n_nodes`, `n_edges`, `types_formation` and
#'   `types_persistence` (the node types of the tables, 0 for none), and its
#'   sampler: `mode` (`"chain"`, `"separable"`, `"exact: thinning"` or
#'   `"exact: types"`), `stop` (`"tergm"`, `"per_node"` or `"fixed"`),
#'   `per_node` (`NA` unless `stop` is `"per_node"`) and
#'   `discordance_fraction`. An error if the pointer is invalid (the model was
#'   saved and restored: compile it again).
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
    cat("sampler:", sampler_text(info), "\n")
  }
  invisible(x)
}

#' A compiled model's sampler, in words
#' @noRd
sampler_text <- function(info) {
  proposals <- switch(info$stop,
                      tergm = "tergm's adaptive rule",
                      per_node = sprintf("%g proposals per node", info$per_node),
                      fixed = "a fixed number of proposals")
  switch(info$mode,
         chain = sprintf("tergm's chain, %s, discordance fraction %g", proposals, info$discordance_fraction),
         separable = sprintf("the separable step, %s", proposals),
         paste0(sub("exact: ", "an exact draw by ", info$mode, fixed = TRUE), ", no proposals"))
}

#' New controls for a compiled STERGM
#'
#' The number of proposals and tergm's settings can change; the sampler
#' cannot (the mode: tergm's chain, the separable step or an exact draw). It is
#' fixed when the model is compiled, and a control with another mode is an
#' error, not a switch: compile the model again to change it.
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]).
#' @param control [stergm_control()], with the model's mode.
#' @return `model`, invisibly (it is updated in place).
#' @export
compiled_set_control <- function(model, control) {
  rs(.Call(wrap__rs_compiled_set_control, model$ptr, control_values(control)))
  invisible(model)
}

#' Calibrate the number of proposals per node
#'
#' Measures how many Metropolis-Hastings proposals per node a compiled STERGM's
#' time step needs, once per model: many independent steps from the model's
#' current network with `reference` proposals per node, enough for the step to
#' have converged, each read on the way after each number of `ladder` (a step
#' with fewer proposals is exactly the start of one with more). Each step is
#' summarized by its flows: the formations each formation statistic counts
#' (its change from y0 to y0 | y1) and the dissolutions each persistence
#' statistic counts (from y0 & y1 to y0; the formation statistics without a
#' persistence model). A candidate passes when the mean of every flow is
#' equivalent to the reference's: two one-sided tests at level `alpha` with a
#' margin of `margin` times the reference's mean, on the differences within each
#' replicate (a paired test). The threshold is the smallest
#' candidate that passes (a failure above it means too few replicates, as more
#' proposals never take a step further from its distribution); the
#' recommendation is the threshold times `safety`.
#'
#' Only the flows the replicates resolve are tested: those whose interval, for
#' a candidate as good as the reference, would take at most a third of the
#' margin (it then fails by chance with probability about 0.1%). A flow of
#' mean 0, or one too noisy for the margin (rare levels), is reported but left
#' out of the decision; `flows$needed` is the number of replicates that would
#' test it. The flows grow with the population, so a larger network needs
#' fewer replicates. The cost is about `replicates * reference` proposals per
#' node: with the defaults, 4,000 steps of 16 proposals per node. Per node, the result holds
#' at other sizes. The model is not changed; it cannot be interrupted.
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]) at equilibrium, on
#'   its fit's network for instance. Its mode is calibrated: tergm's chain, or
#'   the separable step's formation chain (a separable step whose formation is
#'   drawn exactly, or an exact draw, makes no proposals).
#' @param ladder The candidate numbers of proposals per node, increasing, below
#'   `reference`.
#' @param reference The reference's number of proposals per node.
#' @param replicates The number of steps of the reference and of each
#'   candidate.
#' @param margin The equivalence margin, relative to the reference's mean flow.
#' @param alpha The level of each of the two one-sided tests.
#' @param safety The recommendation is the threshold times this factor.
#' @param seed `NULL` to seed the engine from R's generator, or a whole number
#'   from 0 to 2^32 - 1; anything else is an error.
#' @return An `ergmkit_calibration`, a list:
#'   - `per_node`: the recommended number of proposals per node, for
#'     [stergm_control()] with the same `mode`; `NA` if no candidate passes (or
#'     no flow is tested), which [stergm_control()] refuses;
#'   - `mode`: the sampler calibrated, `"chain"` or `"separable"`: the number
#'     holds for it only;
#'   - `threshold`: the smallest passing candidate, `NA` if none;
#'   - `candidates`: a data frame, per candidate, `per_node` and `passes`;
#'   - `flows`: a data frame, per flow, its `name`, the reference's `mean` and
#'     `sd`, whether it is `tested`, and the replicates `needed` to test it;
#'   - `rungs`: a data frame, per candidate and flow, the candidate's `mean`,
#'     the `lower` and `upper` bounds of the (1 - 2 `alpha`) confidence
#'     interval of its difference with the reference's mean, relative to it,
#'     and whether it is `equivalent` (the interval within the margin);
#'   - `settings`: the arguments.
#' @examples
#' n <- 400
#' formation <- ergm_spec(~ edges + concurrent, list())
#' persistence <- ergm_spec(~ edges, list())
#' model <- compile_stergm(NULL, n, formation, persistence, c(-8, -0.5), 2, list(),
#'                         control = stergm_control(per_node = 8))
#' invisible(compiled_step(model, 40, seed = 1))
#' cal <- calibrate_proposals(model, replicates = 200, margin = 0.1, seed = 2)
#' cal
#' compiled_set_control(model, stergm_control(per_node = cal$per_node))
#' @export
calibrate_proposals <- function(model, ladder = 2^(-3:2), reference = 16, replicates = 4000, margin = 0.05,
                                alpha = 0.05, safety = 2, seed = NULL) {
  out <- rs(.Call(wrap__rs_compiled_calibrate, model$ptr, as.numeric(ladder), as.numeric(reference),
               as.integer(replicates), as.numeric(margin), as.numeric(alpha), as.numeric(safety),
               engine_seed(seed)))
  flows <- as.data.frame(out$flows)
  k <- nrow(flows)
  rungs <- data.frame(per_node = rep(out$per_node, each = k), flow = rep(flows$name, length(out$per_node)),
                      mean = out$mean, lower = out$lower, upper = out$upper, equivalent = out$equivalent)
  structure(list(per_node = out$recommended, mode = compiled_info(model)$mode, threshold = out$threshold,
                 candidates = data.frame(per_node = out$per_node, passes = out$passes), flows = flows,
                 rungs = rungs,
                 settings = list(ladder = ladder, reference = reference, replicates = replicates, margin = margin,
                                 alpha = alpha, safety = safety)),
            class = "ergmkit_calibration")
}

#' @export
print.ergmkit_calibration <- function(x, ...) {
  s <- x$settings
  if (!any(x$flows$tested)) {
    cat("ergmkit calibration: no recommendation, the replicates resolve no flow at this margin\n")
  } else if (is.na(x$per_node)) {
    cat("ergmkit calibration: no recommendation, no candidate passes\n")
  } else {
    cat(sprintf("ergmkit calibration: %g proposals per node (threshold %g, safety factor %g)\n", x$per_node,
                x$threshold, s$safety))
  }
  cat(sprintf("for %s; use it with that sampler only\n",
              if (identical(x$mode, "separable")) "the separable step (separable = TRUE)" else "tergm's chain"))
  cat(sprintf("%d steps per candidate against %g per node; margin %g%%, tests at %g\n", s$replicates,
              s$reference, 100 * s$margin, s$alpha))
  tested <- x$flows$name[x$flows$tested]
  r <- x$rungs[x$rungs$flow %in% tested, ]
  worst <- do.call(rbind, lapply(split(r, r$per_node), function(d) {
    d <- d[which.max(pmax(abs(d$lower), abs(d$upper))), ]
    data.frame(per_node = d$per_node, flow = d$flow, lower = sprintf("%+.1f%%", 100 * d$lower),
               upper = sprintf("%+.1f%%", 100 * d$upper))
  }))
  if (!is.null(worst)) {
    worst$passes <- x$candidates$passes[match(worst$per_node, x$candidates$per_node)]
    cat("\nThe farthest tested flow of each candidate (interval of the difference, relative):\n")
    print(worst[c("per_node", "passes", "flow", "lower", "upper")], row.names = FALSE)
    above <- x$candidates$per_node > x$threshold & !x$candidates$passes
    if (!is.na(x$threshold) && any(above)) {
      cat("A candidate above the threshold does not pass: by chance, or the reference's own error; more\n",
          "replicates would settle it.\n", sep = "")
    }
  }
  untested <- x$flows[!x$flows$tested, ]
  if (nrow(untested) > 0) {
    untested <- untested[order(untested$needed, na.last = TRUE), ]
    shown <- utils::head(untested, 5)
    needs <- ifelse(is.na(shown$needed), "mean 0", sprintf("needs %s replicates", format(shown$needed, big.mark = ",", trim = TRUE)))
    cat(sprintf("\nNot tested: %d of %d flows (too noisy for the margin, or of mean 0)%s\n", nrow(untested),
                nrow(x$flows), if (nrow(untested) > 5) "; the closest to being tested:" else ":"))
    cat(paste0("  ", shown$name, " (", trimws(needs), ")"), sep = "\n")
  }
  invisible(x)
}
