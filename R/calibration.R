#' Calibrate the number of proposals per node
#'
#' Measures how many MH proposals per node a compiled STERGM's time step
#' needs, once per model: many independent steps from the model's current
#' network with `reference` proposals per node, enough for the step to have
#' converged, each read on the way after each number of `ladder` (a step with
#' fewer proposals is exactly the start of one with more). Each step is
#' summarized by its flows: the formations each formation statistic counts
#' (its change from y0 to y0 | y1) and the dissolutions each persistence
#' statistic counts (from y0 & y1 to y0; the formation statistics without a
#' persistence model). A candidate passes when the mean of every flow is
#' equivalent to the reference's: two one-sided tests at level `alpha` with a
#' margin of `margin` times the reference's mean, on the differences within
#' each replicate (a paired test). The threshold is the smallest candidate
#' that passes (a failure above it means too few replicates, as more
#' proposals never take a step further from its distribution); the
#' recommendation is the threshold times `safety`.
#'
#' Only the flows the replicates resolve are tested: those whose interval,
#' for a candidate as good as the reference, would take at most a third of
#' the margin (it then fails by chance with probability about 0.1%). A flow
#' of mean 0, or one too noisy for the margin (rare levels), is reported but
#' left out of the decision; `flows$needed` is the number of replicates that
#' would test it. The flows grow with the population, so a larger network
#' needs fewer replicates. Per node, the result holds at other sizes. The
#' model is not changed; the calibration cannot be interrupted.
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
#'   - `flows`: a data frame, per flow, its `name`, the reference's `mean`
#'     and `sd`, whether it is `tested`, and the replicates `needed` to test
#'     it (`NA` for a flow of mean 0);
#'   - `comparisons`: a data frame, per candidate and flow, the candidate's
#'     `mean`, the `lower` and `upper` bounds of the (1 - 2 `alpha`)
#'     confidence interval of its difference with the reference's mean,
#'     relative to it (`NA` for a flow of mean 0), and whether it is
#'     `equivalent` (the interval within the margin);
#'   - `settings`: the arguments.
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
#' compiled_set_control(
#'   model, stergm_control(per_node = calibration$recommended_per_node)
#' )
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
  flows <- report$flows
  flows$needed <- as.numeric(flows$needed)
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

#' @export
print.ergmkit_calibration <- function(x, ...) {
  settings <- x$settings
  if (!any(x$flows$tested)) {
    cat(paste(
      "ergmkit calibration: no recommendation,",
      "the replicates resolve no flow at this margin\n"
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
  tested_flows <- x$flows$name[x$flows$tested]
  tested <- x$comparisons[x$comparisons$flow %in% tested_flows, ]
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
    untested <- untested[order(untested$needed, na.last = TRUE), ]
    shown <- utils::head(untested, 5)
    needs <- ifelse(
      is.na(shown$needed),
      "mean 0",
      sprintf(
        "needs %s replicates",
        format(shown$needed, big.mark = ",", trim = TRUE)
      )
    )
    cat(sprintf(
      paste(
        "\nNot tested: %d of %d flows",
        "(too noisy for the margin, or of mean 0)%s\n"
      ),
      nrow(untested), nrow(x$flows),
      if (nrow(untested) > 5) "; the closest to being tested:" else ":"
    ))
    cat(paste0("  ", shown$name, " (", trimws(needs), ")"), sep = "\n")
  }
  invisible(x)
}
