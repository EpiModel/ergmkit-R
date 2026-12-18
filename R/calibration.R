#' Calibrate the number of proposals per node
#'
#' Measures, once per model, the smallest number of MH proposals per node
#' whose steps match a long reference's on every tested formation and
#' dissolution flow, within `margin`; the recommendation is that number times
#' `safety`. It costs about `replicates * reference` proposals per node, runs
#' from the model's current network without changing the model, and cannot be
#' interrupted.
#'
#' @section Reading the report:
#' The recommendation says nothing about a flow that is not tested. Before
#' using `recommended_per_node`, look at `flows$tested` and `flows$needed`:
#' - `needed` is about resolution: the replicates that would resolve the
#'   flow at the margin (`NA` for a flow of mean 0);
#' - a flow is tested when it is eligible and resolved, `needed` at most
#'   `replicates`. In tergm's chain every flow is eligible. In a separable
#'   step the dissolutions are not, since every candidate shares the
#'   reference's: they are reported but never tested, whatever `needed` and
#'   `replicates`, and the recommendation rests on the formation flows alone;
#' - an eligible flow of mean 0 has no relative margin (`needed` is `NA`):
#'   it is never tested, whatever `replicates` and `margin`;
#' - an eligible flow of nonzero mean that needs more replicates than were
#'   run is not tested either: raise `replicates` or `margin` to test it;
#' - with no tested flow there is no recommendation (`NA`).
#'
#' @param model An `ergmkit_compiled` ([compile_stergm()]) at equilibrium, on
#'   its fit's network for instance. Its sampler is calibrated: tergm's chain,
#'   or the separable step's formation chain (a separable step whose
#'   formation is drawn exactly, or an exact draw, makes no proposals).
#' @param replicates The number of steps of the reference and of each
#'   candidate (the crate's default is 4,000).
#' @param reference The reference's number of proposals per node (the
#'   crate's default is 16). The cost is about `replicates * reference`
#'   proposals per node, hence no default here.
#' @param ladder The candidate numbers of proposals per node, increasing,
#'   below `reference`.
#' @param margin The equivalence margin, relative to the reference's mean
#'   flow.
#' @param alpha The level of each of the two one-sided tests.
#' @param safety The recommendation is the threshold times this factor.
#' @inheritParams simulate_stergm
#' @return An `ergmkit_calibration`, a list:
#'   - `recommended_per_node`: the recommended number of proposals per node,
#'     for [stergm_control()] with the same `sampler`; `NA` if no candidate
#'     passes (or no flow is tested), which [stergm_control()] refuses;
#'   - `sampler`: the sampler calibrated, `"chain"` or `"separable"`: the
#'     number holds for it only;
#'   - `threshold`: the smallest passing candidate, `NA` if none;
#'   - `candidates`: a data frame, per candidate, `per_node` and `passes`;
#'   - `flows`: a data frame, per flow, its `name` (`"formation: "` or
#'     `"dissolution: "`, then its statistic's name in the formation or
#'     persistence spec, the formation spec's without persistence; a name the
#'     spec repeats is followed by the statistic's position in it, as in
#'     `"formation: nodematch.g [statistic 2]"`, and by `" (2)"`, `" (3)"`...
#'     while that is another statistic's name or label), the
#'     reference's `mean` and `sd`, whether it is `tested`, and the
#'     replicates `needed` to resolve it (`NA` for a flow of mean 0), which
#'     test it only if it is eligible; only the tested flows decide the
#'     recommendation;
#'   - `comparisons`: a data frame, per candidate and flow (for each
#'     candidate, the flows in the order of `flows`), the candidate's
#'     `mean`, the `lower` and `upper` bounds of the (1 - 2 `alpha`)
#'     confidence interval of its difference with the reference's mean,
#'     relative to it (`NA` for a flow of mean 0), and whether it is
#'     `equivalent` (the interval within the margin);
#'   - `settings`: a list of the calibration's settings, `ladder`,
#'     `reference`, `replicates`, `margin`, `alpha` and `safety`, as given
#'     (not `seed`).
#' @seealso How the calibration decides, and how to read its report:
#'   `r wiki_link("Stopping rules", "12-Stopping-rules.md#what-it-does")`, in
#'   ergmkit's wiki.
#' @examples
#' n_nodes <- 400
#' formation <- ergm_spec(~ edges + concurrent, list())
#' persistence <- ergm_spec(~edges, list())
#' model <- compile_stergm(NULL, n_nodes, formation, persistence, c(-8, -0.5),
#'   2, list(),
#'   control = stergm_control(per_node = 8)
#' )
#' invisible(compiled_step(model, 40, seed = 1))
#' # 800 steps of 8 proposals per node resolve this model's flows at a 10%
#' # margin; fewer replicates leave them untested, with no recommendation
#' calibration <- calibrate_proposals(model,
#'   replicates = 800, reference = 8,
#'   ladder = c(0.25, 0.5, 1, 2, 4), margin = 0.1, seed = 2
#' )
#' calibration
#' # without a recommendation (NA, which stergm_control() refuses), keep the
#' # control
#' if (!is.na(calibration$recommended_per_node)) {
#'   compiled_set_control(
#'     model, stergm_control(per_node = calibration$recommended_per_node)
#'   )
#' }
#' @export
calibrate_proposals <- function(model, replicates, reference,
                                ladder = 2^(-3:2), margin = 0.05,
                                alpha = 0.05, safety = 2, seed = NULL) {
  settings <- list(
    ladder = ladder, reference = reference, replicates = replicates,
    margin = margin, alpha = alpha, safety = safety
  )
  check_numbers(
    settings[c("reference", "replicates", "margin", "alpha", "safety")]
  )
  if (!(is.numeric(ladder) && all(is.finite(ladder)))) {
    stop(ergmkit_error(
      "`ladder` must be finite numbers, not ", deparse1(ladder)
    ))
  }
  engine_settings <- settings
  engine_settings$ladder <- I(as.numeric(ladder))
  report_json <- engine_value(.Call(
    wrap__rs_compiled_calibrate, model$pointer, engine_json(engine_settings),
    engine_seed(seed)
  ))
  report <- jsonlite::fromJSON(report_json)
  flows <- data.frame(
    name = flow_names(report$flows, model),
    report$flows[c("mean", "sd", "tested")],
    needed = as.numeric(report$flows$needed)
  )
  candidates <- report$candidates
  comparisons <- data.frame(
    per_node = rep(candidates$per_node, each = nrow(flows)),
    flow = rep(flows$name, nrow(candidates)),
    mean = as.numeric(unlist(candidates$mean)),
    lower = as.numeric(unlist(candidates$lower)),
    upper = as.numeric(unlist(candidates$upper)),
    equivalent = as.logical(unlist(candidates$equivalent))
  )
  structure(
    list(
      recommended_per_node = report$per_node %||% NA_real_,
      sampler = summary(model)$sampler,
      threshold = report$threshold %||% NA_real_,
      candidates = candidates[c("per_node", "passes")],
      flows = flows,
      comparisons = comparisons,
      settings = settings
    ),
    class = "ergmkit_calibration"
  )
}

#' The names of a calibration's flows, `"formation: <statistic>"` or
#' `"dissolution: <statistic>"`, with the labels of the model's specs'
#' statistics (`statistic_labels()`)
#'
#' @param flows The engine's flows: their `direction` and the zero-based
#'   `statistic_index` of their statistic in its spec.
#' @inheritParams calibrate_proposals
#' @noRd
flow_names <- function(flows, model) {
  # without a persistence model, the dissolutions count formation statistics
  labels_by_direction <- list(
    formation = statistic_labels(model$formation$names),
    dissolution = statistic_labels(
      (model$persistence %||% model$formation)$names
    )
  )
  statistics <- vapply(seq_along(flows$direction), function(k) {
    labels_by_direction[[flows$direction[k]]][flows$statistic_index[k] + 1]
  }, "")
  paste(flows$direction, statistics, sep = ": ")
}

#' A spec's statistics' labels, one per statistic, in order, all distinct: a
#' name the spec has once is its label; a name it repeats takes the
#' statistic's position, `"<name> [statistic <position>]"`, then `" (2)"`,
#' `" (3)"`... while that label is another statistic's name or label
#'
#' @param statistic_names The spec's statistics' names.
#' @noRd
statistic_labels <- function(statistic_names) {
  is_repeated <- statistic_names %in%
    statistic_names[duplicated(statistic_names)]
  spec_labels <- statistic_names
  # the names kept as they are, reserved before any label is made
  taken <- statistic_names[!is_repeated]
  for (position in which(is_repeated)) {
    by_position <- sprintf(
      "%s [statistic %d]", statistic_names[position], position
    )
    label <- by_position
    copy <- 1
    while (label %in% taken) {
      copy <- copy + 1
      label <- sprintf("%s (%d)", by_position, copy)
    }
    spec_labels[position] <- label
    taken <- c(taken, label)
  }
  spec_labels
}

#' @export
print.ergmkit_calibration <- function(x, ...) {
  settings <- x$settings
  if (!any(x$flows$tested)) {
    cat(paste(
      "ergmkit calibration: no recommendation,",
      "no flow is tested at this margin\n"
    ))
  } else if (is.na(x$recommended_per_node)) {
    cat("ergmkit calibration: no recommendation, no candidate passes\n")
  } else {
    cat(sprintf(
      paste(
        "ergmkit calibration: %g proposals per node",
        "(threshold %g, safety factor %g)\n"
      ),
      x$recommended_per_node, x$threshold, settings$safety
    ))
  }
  cat(sprintf(
    "for %s; use it with that sampler only\n",
    sampler_description(list(sampler = x$sampler))
  ))
  cat(sprintf(
    "%d steps per candidate against %g per node; margin %g%%, tests at %g\n",
    settings$replicates, settings$reference, 100 * settings$margin,
    settings$alpha
  ))
  # by position, not name: the comparisons list every flow, in order, for
  # each candidate
  tested <- x$comparisons[rep_len(x$flows$tested, nrow(x$comparisons)), ]
  farthest <- do.call(rbind, lapply(
    split(tested, tested$per_node),
    function(rows) {
      widest <- rows[which.max(pmax(abs(rows$lower), abs(rows$upper))), ]
      data.frame(
        per_node = widest$per_node,
        flow = widest$flow,
        lower = sprintf("%+.1f%%", 100 * widest$lower),
        upper = sprintf("%+.1f%%", 100 * widest$upper)
      )
    }
  ))
  if (!is.null(farthest)) {
    farthest$passes <- x$candidates$passes[
      match(farthest$per_node, x$candidates$per_node)
    ]
    cat(paste(
      "\nThe farthest tested flow of each candidate",
      "(interval of the difference, relative):\n"
    ))
    print(farthest[c("per_node", "passes", "flow", "lower", "upper")],
      row.names = FALSE
    )
    above <- x$candidates$per_node > x$threshold & !x$candidates$passes
    if (!is.na(x$threshold) && any(above)) {
      cat(
        "A candidate above the threshold does not pass: by chance, or the ",
        "reference's own error; more\nreplicates would settle it.\n",
        sep = ""
      )
    }
  }
  untested <- x$flows[!x$flows$tested, ]
  if (nrow(untested) > 0) {
    is_shared <- x$sampler == "separable" &
      startsWith(untested$name, "dissolution:")
    # the flows closest to being tested first; shared ones never are
    shown_rows <- utils::head(
      order(is_shared, untested$needed, na.last = TRUE), 5
    )
    shown <- untested[shown_rows, ]
    needs <- ifelse(
      is_shared[shown_rows],
      "shared with the reference, never tested",
      ifelse(
        is.na(shown$needed),
        "mean 0",
        sprintf(
          "needs %s replicates",
          format(shown$needed, big.mark = ",", trim = TRUE)
        )
      )
    )
    cat(sprintf(
      paste(
        "\nNot tested: %d of %d flows",
        "(too noisy for the margin, of mean 0,",
        "or a separable step's dissolutions)%s\n"
      ),
      nrow(untested), nrow(x$flows),
      if (nrow(untested) > 5) "; the closest to being tested:" else ":"
    ))
    cat(paste0("  ", shown$name, " (", trimws(needs), ")"), sep = "\n")
  }
  invisible(x)
}
