#' Control of the STERGM time step
#'
#' tergm's adaptive number of MH proposals per step (`MCMC.burnin.*` of
#' `tergm::control.simulate.formula.tergm()`) and the discordTNT proposal's
#' discordance fraction; or a number of proposals per node; and tergm's
#' single chain, the separable step or an exact draw.
#' `as_stergm_control()` takes tergm's settings from a tergm control list.
#'
#' tergm's rule takes fewer proposals per node as the population grows, and
#' the networks thin at large sizes; `per_node` makes the work grow with the
#' population instead. The separable step draws persistence exactly (one
#' Bernoulli per edge of the previous network; the persistence model must be
#' dyad-independent) and formation exactly by thinning when its terms allow
#' it, by MCMC over the previous network's non-edges otherwise. Its target is
#' the step's distribution, which tergm's chain reaches when it runs long
#' enough; its draws are not tergm's. An exact draw replaces the network with
#' a fresh draw from the formation model at every step (no persistence model,
#' and a dyad-independent formation model).
#'
#' A control is the crate's (`ergmkit::Control`), checked by the engine when a
#' model is compiled or takes it: a setting out of range is an error then.
#' Nothing is dropped or replaced silently: settings that do not go together
#' are an error rather than one of them ignored, and a `per_node` of `NA` (a
#' calibration that found no number) is an error, not tergm's rule. The
#' sampler (`separable`, `exact`) is fixed when a model is compiled:
#' [compiled_set_control()] refuses to change it.
#'
#' @section Which sampler:
#' The crate's wiki page "Choosing a sampler"
#' (`src/rust/ergmkit/docs/wiki/13-Choosing-a-sampler.md`) says why:
#' - **parity with tergm:** `stergm_control()`, tergm's chain and rule, or
#'   `as_stergm_control(tergm_control)`;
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
#' not. A sampler that does not fit the model is refused when the model is
#' compiled or its control set.
#'
#' @param min_proposals,max_proposals tergm's `MCMC.burnin.min` and
#'   `MCMC.burnin.max`, with its defaults: the bounds on the number of
#'   proposals of a step.
#' @param p_value_threshold tergm's `MCMC.burnin.pval`, with its default.
#'   After `min_proposals`, the step tests whether the number of dyads it has
#'   toggled still grows; once the test's p-value exceeds this threshold, it
#'   makes its last proposals.
#' @param extra_proposals_factor tergm's `MCMC.burnin.add`, with its default:
#'   once the test passes, the step makes this factor times the proposals made
#'   so far, then ends.
#' @param discordance_fraction The probability that a proposal is drawn among
#'   the dyads toggled during the step (tergm's 0.5; 0 for duration-1
#'   networks, as EpiModel does). For `as_stergm_control()`, `NULL` takes it
#'   from `tergm_control$MCMC.prop.args` (0.5 if not set).
#' @param per_node `NULL` for tergm's rule, or a number of proposals per node
#'   per step.
#' @param separable `TRUE` for the separable step (models with persistence).
#' @param exact `NULL`, or `"thinning"` or `"types"` for an exact draw at
#'   every step (see [simulate_exact()]); it makes no proposals, so it goes
#'   without `per_node` and `separable`.
#' @param tergm_control A `tergm::control.simulate.formula.tergm()` list.
#' @return An `ergmkit_control`, for [simulate_stergm()], [compile_stergm()]
#'   and [compiled_set_control()]: the arguments by name. Its print says the
#'   sampler in words. Edit it with `stergm_control()`, not by hand: a control
#'   is checked again when used, and a name it does not know is an error.
#' @examples
#' stergm_control(per_node = 2, separable = TRUE)
#' stergm_control(exact = "types")
#' @export
stergm_control <- function(min_proposals = 1000, max_proposals = 1e5,
                           p_value_threshold = 0.5, extra_proposals_factor = 1,
                           discordance_fraction = 0.5, per_node = NULL,
                           separable = FALSE, exact = NULL) {
  check_numbers(list(
    min_proposals = min_proposals,
    max_proposals = max_proposals,
    p_value_threshold = p_value_threshold,
    extra_proposals_factor = extra_proposals_factor,
    discordance_fraction = discordance_fraction
  ))
  if (!is.null(per_node) && !is_finite_number(per_node)) {
    stop(ergmkit_error(
      "`per_node` must be one finite number, or NULL for tergm's rule, not ",
      deparse1(per_node),
      if (identical(length(per_node), 1L) && is.na(per_node)) {
        " (a calibration that found no number gives NA)"
      }
    ))
  }
  is_one_string <- is.character(exact) && length(exact) == 1 && !is.na(exact)
  if (!is.null(exact) && !is_one_string) {
    stop(ergmkit_error(
      "`exact` must be NULL or one string, not ", deparse1(exact)
    ))
  }
  if (!(isTRUE(separable) || isFALSE(separable))) {
    stop(ergmkit_error("`separable` must be TRUE or FALSE"))
  }
  if (!is.null(exact) && separable) {
    stop(ergmkit_error("`separable` or `exact`, not both"))
  }
  if (!is.null(exact) && !is.null(per_node)) {
    stop(ergmkit_error(
      "`exact` makes no proposals: it goes without `per_node`"
    ))
  }
  structure(
    list(
      min_proposals = min_proposals,
      max_proposals = max_proposals,
      p_value_threshold = p_value_threshold,
      extra_proposals_factor = extra_proposals_factor,
      discordance_fraction = discordance_fraction,
      per_node = per_node,
      separable = separable,
      exact = exact
    ),
    class = "ergmkit_control"
  )
}

#' @rdname stergm_control
#' @export
as_stergm_control <- function(tergm_control, discordance_fraction = NULL,
                              per_node = NULL, separable = FALSE) {
  settings <- c(
    "MCMC.burnin.min", "MCMC.burnin.max", "MCMC.burnin.pval", "MCMC.burnin.add"
  )
  absent <- settings[vapply(settings, function(setting) {
    is.null(tergm_control[[setting]])
  }, TRUE)]
  if (length(absent)) {
    stop(ergmkit_error(
      "`tergm_control` is not a tergm control list: no ",
      paste(absent, collapse = ", ")
    ))
  }
  stergm_control(
    min_proposals = tergm_control[["MCMC.burnin.min"]],
    max_proposals = tergm_control[["MCMC.burnin.max"]],
    p_value_threshold = tergm_control[["MCMC.burnin.pval"]],
    extra_proposals_factor = tergm_control[["MCMC.burnin.add"]],
    discordance_fraction = discordance_fraction %||%
      tergm_control[["MCMC.prop.args"]][["discordance_fraction"]] %||% 0.5,
    per_node = per_node,
    separable = separable
  )
}

#' @export
print.ergmkit_control <- function(x, ...) {
  control <- engine_control(x)
  cat("ergmkit control:", sampler_description(sampler_settings(control)), "\n")
  if (is.null(x$per_node) && is.null(x$exact)) {
    cat(sprintf(
      paste(
        "tergm's rule: min_proposals %g, max_proposals %g,",
        "p_value_threshold %g, extra_proposals_factor %g\n"
      ),
      x$min_proposals, x$max_proposals, x$p_value_threshold,
      x$extra_proposals_factor
    ))
  }
  invisible(x)
}

#' A control checked again: one from [stergm_control()], with only its names
#' @noRd
checked_control <- function(control) {
  if (!inherits(control, "ergmkit_control")) {
    stop(ergmkit_error(
      "`control` must come from stergm_control() or as_stergm_control()"
    ))
  }
  unknown <- setdiff(names(control), names(formals(stergm_control)))
  if (length(unknown)) {
    stop(ergmkit_error(
      "control: unknown setting ", paste0("`", unknown, "`", collapse = ", ")
    ))
  }
  do.call(stergm_control, unclass(control))
}

#' A control as the crate takes it (`ergmkit::Control`): a list, to send as
#' JSON (`engine_json()`)
#' @noRd
engine_control <- function(control) {
  control <- checked_control(control)
  stopping_rule <- if (is.null(control$per_node)) {
    list(tergm = list(
      min_proposals = control$min_proposals,
      max_proposals = control$max_proposals,
      pval = control$p_value_threshold,
      add = control$extra_proposals_factor
    ))
  } else {
    list(per_node = control$per_node)
  }
  sampler <- if (!is.null(control$exact)) {
    list(exact = control$exact)
  } else if (control$separable) {
    "separable"
  } else {
    "chain"
  }
  list(
    stop = stopping_rule,
    discordance_fraction = control$discordance_fraction,
    sampler = sampler
  )
}

#' The sampler of a control as the crate takes it (`engine_control()`, or the
#' crate's JSON read back): `sampler` (`"chain"`, `"separable"`,
#' `"exact: thinning"` or `"exact: types"`), `stopping_rule` (`"tergm"`,
#' `"per_node"` or `"fixed"`), `per_node` (`NA` unless `stopping_rule` is
#' `"per_node"`) and `discordance_fraction`
#' @noRd
sampler_settings <- function(control) {
  sampler <- control$sampler
  if (is.list(sampler)) sampler <- paste0(names(sampler), ": ", sampler[[1]])
  list(
    sampler = sampler,
    stopping_rule = names(control$stop),
    per_node = control$stop$per_node %||% NA_real_,
    discordance_fraction = control$discordance_fraction
  )
}

#' A sampler in words, from `sampler_settings()`; without a `stopping_rule`
#' and a `discordance_fraction`, the sampler alone
#' @noRd
sampler_description <- function(settings) {
  proposals <- switch(settings$stopping_rule %||% "none",
    none = NULL,
    tergm = "tergm's adaptive rule",
    per_node = sprintf("%g proposals per node", settings$per_node),
    fixed = "a fixed number of proposals",
    paste("the stopping rule", settings$stopping_rule)
  )
  discordance <- if (!is.null(settings$discordance_fraction)) {
    sprintf("discordance fraction %g", settings$discordance_fraction)
  }
  switch(settings$sampler,
    chain = paste(c("tergm's chain", proposals, discordance), collapse = ", "),
    separable = paste(c("the separable step", proposals), collapse = ", "),
    paste0(
      sub("exact: ", "an exact draw by ", settings$sampler, fixed = TRUE),
      " at every step, no proposals"
    )
  )
}
