#' Control of the STERGM time step
#'
#' How a time step is drawn: its sampler (tergm's chain, the separable step or
#' an exact draw), and how many MH proposals it makes (tergm's adaptive rule,
#' or a number per node). `as_stergm_control()` takes tergm's settings from a
#' tergm control list.
#'
#' A control is the crate's (`ergmkit::Control`). R checks that each setting
#' is one value of the right type, and that the arguments go together; the
#' engine checks the ranges of the settings it receives, and whether the
#' sampler fits the model, when a model is compiled or takes the control. No
#' setting is replaced silently: a `per_node` of `NA` (a calibration that
#' found no number) is an error, not tergm's rule. The sampler is fixed when a
#' model is compiled: [compiled_set_control()] refuses to change it.
#'
#' A control keeps every setting, including those its sampler and stopping
#' rule leave inactive, which are not an error. With `per_node`, tergm's four
#' settings (`min_proposals` to `extra_proposals_factor`) are not sent to the
#' engine, so their ranges go unchecked. With `exact`, they are sent and
#' checked, but unused. `discordance_fraction` is always sent and checked, but
#' only tergm's chain uses it.
#'
#' @param min_proposals,max_proposals tergm's `MCMC.burnin.min` and
#'   `MCMC.burnin.max`, with its defaults: the bounds on the number of
#'   proposals of a step.
#' @param p_value_threshold tergm's `MCMC.burnin.pval`, with its default: the
#'   p-value above which tergm's test ends the step, after the proposals of
#'   `extra_proposals_factor`.
#' @param extra_proposals_factor tergm's `MCMC.burnin.add`, with its default:
#'   once the test passes, the step makes this factor times the proposals made
#'   so far, then ends.
#' @param discordance_fraction The probability that a proposal is drawn among
#'   the dyads toggled during the step (tergm's 0.5; 0 for duration-1
#'   networks). For `as_stergm_control()`, `NULL` takes it from
#'   `tergm_control$MCMC.prop.args` (0.5 if not set).
#' @param per_node `NULL` for tergm's rule, or a number of proposals per node
#'   per step, from [calibrate_proposals()].
#' @param separable `TRUE` for the separable step, which draws persistence
#'   exactly: it needs a dyad-independent persistence model.
#' @param exact `NULL`, or `"thinning"` or `"types"` for an exact draw from
#'   the formation model at every step (as [simulate_exact()]): it needs no
#'   persistence model and a dyad-independent formation model. It makes no
#'   proposals, so it goes without `per_node` and `separable`. `"types"`
#'   takes categorical attributes whose levels make at most 2,048
#'   combinations; `"thinning"` takes any attributes.
#' @param tergm_control A `tergm::control.simulate.formula.tergm()` list.
#' @return An `ergmkit_control`, for [simulate_stergm()], [compile_stergm()]
#'   and [compiled_set_control()]: the arguments by name. Its print says the
#'   sampler in words and, for chain and separable steps, the configured
#'   stopping rule. A separable step draws a dyad-independent formation model
#'   exactly, and then ignores that rule. Edit it with `stergm_control()`, not
#'   by hand: a control is checked again when used, and a name it does not
#'   know is an error.
#' @seealso Which sampler and stopping rule for which model, and why:
#'   `r wiki_link("Choosing a sampler", "13-Choosing-a-sampler.md")` and
#'   `r wiki_link("Stopping rules", "12-Stopping-rules.md")`, in ergmkit's
#'   wiki. [ergm_spec()] says which terms are dyad-independent.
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
  if (!is.null(exact) && !is_one_string(exact)) {
    stop(ergmkit_error(
      "`exact` must be NULL or one string, not ", deparse1(exact)
    ))
  }
  if (!is.null(exact)) {
    # without class or names: the JSON writer refuses some classes (noquote)
    exact <- as.character(unclass(exact))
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
