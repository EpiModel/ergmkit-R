## Simulation on edgelists. Thin wrappers: inputs are checked once, by the
## Rust side's constructors (their errors become R errors). A one-call
## simulation compiles the model, steps it and drops it. Random numbers come from the engine's own generator,
## seeded from R's (`set.seed()` makes a run reproducible) unless `seed` is
## given.

#' Control of the STERGM time step
#'
#' tergm's adaptive number of Metropolis-Hastings proposals per step
#' (`MCMC.burnin.*` of `tergm::control.simulate.formula.tergm()`) and the
#' discordTNT proposal's discordance fraction; or a number of proposals per
#' node; and tergm's single chain, the separable step or an exact draw.
#' `as_stergm_control()` takes tergm's settings from a tergm control list.
#'
#' tergm's rule takes fewer proposals per node as the population grows, and
#' the networks thin at large sizes; `per_node` makes the work grow with the
#' population instead. The separable step draws persistence exactly (one
#' Bernoulli per edge of the previous network; the persistence model must be
#' dyad-independent) and formation exactly by thinning when its terms allow it,
#' by MCMC over the previous network's non-edges otherwise. Its target is the
#' step's distribution, which tergm's chain reaches when it runs long enough;
#' its draws are not tergm's. An exact draw replaces the network with a fresh
#' draw from the formation model at every step (no persistence model, and a
#' dyad-independent formation model).
#'
#' @section Which sampler:
#' The crate's wiki page "Choosing a sampler"
#' (`src/rust/ergmkit/docs/wiki/13-Choosing-a-sampler.md`) says why:
#' - **parity with tergm:** `stergm_control()`, tergm's chain and rule, or
#'   `as_stergm_control(ctl)`;
#' - **a dyad-independent persistence model:** `separable = TRUE`, with
#'   `per_node` from [calibrate_proposals()] if the formation model is
#'   dyad-dependent (otherwise the step is exact and makes no proposals);
#' - **a dyad-dependent persistence model:** `per_node` from
#'   [calibrate_proposals()];
#' - **duration 1 (no persistence model), dyad-independent formation:**
#'   `exact = "thinning"`, or `"types"`, faster when the attributes are
#'   categorical with few node types;
#' - **duration 1, dyad-dependent formation:** `discordance_fraction = 0` and
#'   a large `per_node`, from [calibrate_proposals()] with a longer ladder and
#'   reference.
#'
#' `edges`, `nodematch`, `nodefactor`, `nodemix`, `nodecov`, `absdiff` and
#' blocks are dyad-independent; `concurrent`, `degrange` and `isolates` are
#' not. A mode that does not fit the model is refused when the model is
#' compiled or its control set.
#'
#' @param min_proposals,max_proposals,pval,add tergm's `MCMC.burnin.min`,
#'   `MCMC.burnin.max`, `MCMC.burnin.pval` and `MCMC.burnin.add`, with its
#'   defaults: the bounds on the number of proposals of a step, and its test.
#' @param discordance_fraction The probability that a proposal is drawn among
#'   the dyads toggled during the step (tergm's 0.5; 0 for duration-1
#'   networks, as EpiModel does). For `as_stergm_control()`, `NULL` takes it
#'   from `ctl$MCMC.prop.args` (0.5 if not set).
#' Nothing is dropped or replaced silently: `per_node` must be a positive
#' number (a calibration that found none gives `NA`, an error here), and
#' settings that do not go together are an error rather than one of them
#' ignored. The sampler (`separable`, `exact`) is fixed when a model is
#' compiled: [compiled_set_control()] refuses to change it.
#'
#' @param per_node `NULL` for tergm's rule, or a positive number of proposals
#'   per node per step.
#' @param separable `TRUE` for the separable step (models with persistence).
#' @param exact `NULL`, or `"thinning"` or `"types"` for an exact draw at every
#'   step (see [simulate_exact()]); it makes no proposals, so it goes without
#'   `per_node` and `separable`.
#' @param ctl A `control.simulate.formula.tergm()` list.
#' @return An `ergmkit_control`, for [simulate_stergm()], [compile_stergm()]
#'   and [compiled_set_control()]: the arguments by name, checked. Its print
#'   says the sampler in words. Edit it with `stergm_control()`, not by hand:
#'   a control is checked again when used, and a name it does not know is an
#'   error.
#' @examples
#' stergm_control(per_node = 2, separable = TRUE)
#' stergm_control(exact = "types")
#' @export
stergm_control <- function(min_proposals = 1000, max_proposals = 1e5, pval = 0.5, add = 1,
                           discordance_fraction = 0.5, per_node = NULL, separable = FALSE, exact = NULL) {
  if (!is.null(per_node) && !(is.numeric(per_node) && length(per_node) == 1 && is.finite(per_node) &&
                                per_node > 0)) {
    stop("`per_node` must be one positive number, or NULL for tergm's rule, not ", deparse1(per_node),
         if (identical(length(per_node), 1L) && is.na(per_node)) " (a calibration that found no number gives NA)",
         call. = FALSE)
  }
  if (!is.null(exact) && separable) stop("`separable` or `exact`, not both", call. = FALSE)
  if (!is.null(exact) && !is.null(per_node)) {
    stop("`exact` makes no proposals: it goes without `per_node`", call. = FALSE)
  }
  if (!is.null(exact)) exact <- match.arg(exact, c("thinning", "types"))
  if (!(isTRUE(separable) || isFALSE(separable))) stop("`separable` must be TRUE or FALSE", call. = FALSE)
  structure(list(min_proposals = min_proposals, max_proposals = max_proposals, pval = pval, add = add,
                 discordance_fraction = discordance_fraction, per_node = per_node, separable = separable,
                 exact = exact),
            class = "ergmkit_control")
}

#' @export
print.ergmkit_control <- function(x, ...) {
  x <- control_checked(x)
  proposals <- if (is.null(x$per_node)) {
    sprintf("tergm's adaptive rule (min_proposals %g, max_proposals %g, pval %g, add %g)", x$min_proposals,
            x$max_proposals, x$pval, x$add)
  } else {
    sprintf("%g proposals per node", x$per_node)
  }
  cat("ergmkit control:", if (!is.null(x$exact)) {
    paste("an exact draw by", x$exact, "at every step, no proposals")
  } else if (x$separable) {
    paste("the separable step,", proposals)
  } else {
    sprintf("tergm's chain, %s, discordance fraction %g", proposals, x$discordance_fraction)
  }, "\n")
  invisible(x)
}

#' A control checked again: one from [stergm_control()], with only its names
#' @noRd
control_checked <- function(control) {
  if (!inherits(control, "ergmkit_control")) {
    stop("`control` must come from stergm_control() or as_stergm_control()", call. = FALSE)
  }
  do.call(stergm_control, unclass(control))
}

#' A control as the Rust side reads it: the settings in a fixed order, the
#' sampler as a code (0 tergm's chain, 1 the separable step, 2 and 3 an exact
#' draw by thinning and by types) and `per_node` 0 for tergm's rule. Internal:
#' the codes go no further than the call.
#' @noRd
control_values <- function(control) {
  x <- control_checked(control)
  mode <- if (is.null(x$exact)) as.numeric(x$separable) else c(thinning = 2, types = 3)[[x$exact]]
  as.numeric(c(x$min_proposals, x$max_proposals, x$pval, x$add, x$discordance_fraction, x$per_node %||% 0, mode))
}

#' @rdname stergm_control
#' @export
as_stergm_control <- function(ctl, discordance_fraction = NULL, per_node = NULL, separable = FALSE) {
  need <- c("MCMC.burnin.min", "MCMC.burnin.max", "MCMC.burnin.pval", "MCMC.burnin.add")
  missing <- need[vapply(need, function(n) is.null(ctl[[n]]), TRUE)]
  if (length(missing)) {
    stop("`ctl` is not a tergm control list: no ", paste(missing, collapse = ", "), call. = FALSE)
  }
  df <- discordance_fraction %||% ctl[["MCMC.prop.args"]][["discordance_fraction"]] %||% 0.5
  stergm_control(ctl[["MCMC.burnin.min"]], ctl[["MCMC.burnin.max"]], ctl[["MCMC.burnin.pval"]],
                 ctl[["MCMC.burnin.add"]], df, per_node, separable)
}

#' STERGM time steps
#'
#' tergm's time step (`simulate(..., dynamic = TRUE)` on
#' `~ Form(formation) + Persist(persistence)`): discordTNT proposals and
#' tergm's adaptive number of them, by the Rust engine. With no persistence
#' model, the step simulates the formation model alone from the current
#' network, as EpiModel does for duration-1 networks (with
#' `discordance_fraction = 0`).
#'
#' @param el The current edges: a two-column matrix of 1-based node positions
#'   (row k of `attrs`), or `NULL` for none.
#' @param n The number of nodes.
#' @param formation,persistence `ergmkit_spec`s ([ergm_spec()]); `persistence`
#'   `NULL` for none.
#' @param coef_form,coef_pers Their coefficients, one per statistic
#'   ([spec_coefs()]); -Inf for structural zeros.
#' @param attrs The nodes' attributes, a named list with those of both specs.
#' @param control [stergm_control()].
#' @param nsteps The number of time steps.
#' @param seed `NULL` to seed the engine from R's generator, or a whole number
#'   from 0 to 2^32 - 1; anything else is an error.
#' @return The edges after the steps, a sorted two-column matrix, with the
#'   number of MH proposals of each step as attribute `n_mh`.
#' @export
simulate_stergm <- function(el, n, formation, persistence = NULL, coef_form, coef_pers = NULL, attrs,
                            control = stergm_control(), nsteps = 1L, seed = NULL) {
  model <- compile_stergm(el, n, formation, persistence, coef_form, coef_pers, attrs, control)
  compiled_step(model, nsteps, seed)
}

#' Exact draws from a dyad-independent ERGM
#'
#' Every dyad is an edge independently, with its probability under the model.
#' By Poisson thinning (EpiModelHIV-p's `simulate_dyadindep()` method), which
#' handles numeric attributes, or by node types, which needs categorical ones.
#'
#' @param n The number of nodes.
#' @param spec An `ergmkit_spec` of dyad-independent terms.
#' @param coef Its coefficients, one per statistic ([spec_coefs()]).
#' @param attrs The nodes' attributes, a named list.
#' @param method `"thinning"` or `"types"`.
#' @param seed `NULL` to seed the engine from R's generator, or a whole number
#'   from 0 to 2^32 - 1; anything else is an error.
#' @return The edges, a sorted two-column matrix.
#' @export
simulate_exact <- function(n, spec, coef, attrs, method = c("thinning", "types"), seed = NULL) {
  model <- compile_stergm(NULL, n, spec, NULL, coef, NULL, attrs, stergm_control(exact = match.arg(method)))
  out <- compiled_step(model, 1L, seed)
  attr(out, "n_mh") <- NULL
  out
}

#' Change statistics
#'
#' For each dyad, the spec's statistics with the dyad as an edge minus
#' without it, on the network of `el`: what the engine's sampler uses, to
#' check against ergm.
#'
#' @inheritParams simulate_stergm
#' @param spec An `ergmkit_spec`.
#' @param dyads A two-column matrix of node pairs.
#' @return A matrix, one row per dyad and one column per statistic.
#' @export
change_stats <- function(spec, attrs, el, n, dyads) {
  el <- el %||% matrix(0L, 0, 2)
  a <- spec_attrs(spec, attrs)
  x <- rs(.Call(wrap__rs_change_stats, as.integer(n), as.integer(el[, 1]), as.integer(el[, 2]), spec$json,
             a$values, a$levels, as.integer(dyads[, 1]), as.integer(dyads[, 2])))
  matrix(x, nrow = nrow(dyads), byrow = TRUE, dimnames = list(NULL, spec$names))
}

#' The attributes a spec reads, in its order: the raw vectors of `attrs`
#' (coded on the Rust side, as `match()` would) and each categorical
#' attribute's levels (`NULL` for a numeric one). Empty lists for no spec.
#' @noRd
spec_attrs <- function(spec, attrs) {
  a <- spec$spec$attributes
  list(values = lapply(a, function(x) attrs[[x$name]]),
       levels = lapply(a, function(x) if (!isTRUE(x$numeric)) spec$values[[x$name]]))
}

#' The engine's seed: `seed`, or one drawn from R's generator
#' @noRd
engine_seed <- function(seed) {
  # a u32 from R's generator: two draws of 16 bits
  as.numeric(seed %||% sum((sample.int(65536L, 2L, replace = TRUE) - 1) * c(65536, 1)))
}
