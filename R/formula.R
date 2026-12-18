#' The nodes' attributes as a named list, their names checked
#' (`utf8_attribute_names()`) before a network's values are read
#'
#' @param x A named list, a data frame, or a `network` or `networkLite`
#'   object.
#' @noRd
node_attribute_list <- function(x) {
  if (!inherits(x, "network")) {
    return(utf8_named_attributes(as.list(x)))
  }
  # network sorts the names, which fails on one marked "bytes"
  listed_names <- tryCatch(
    as.character(network::list.vertex.attributes(x)),
    error = function(e) {
      stop(ergmkit_error(
        "the network's attribute names cannot be listed: ", conditionMessage(e)
      ))
    }
  )
  attribute_names <- utf8_attribute_names(listed_names)
  attribute_values <- lapply(listed_names, function(name) {
    network::get.vertex.attribute(x, name)
  })
  stats::setNames(attribute_values, attribute_names)
}

#' The nodes' attributes with their names in UTF-8
#' (`utf8_attribute_names()`)
#'
#' @param node_attributes The nodes' attributes, a named list.
#' @noRd
utf8_named_attributes <- function(node_attributes) {
  if (is.null(names(node_attributes))) {
    return(node_attributes)
  }
  names(node_attributes) <- utf8_attribute_names(names(node_attributes))
  node_attributes
}

#' Attribute names in UTF-8 (`utf8_strings()`), each given once as text,
#' whatever its encoding, so that a name selects one attribute
#' (`selected_attributes()`)
#'
#' @param attribute_names The names of the nodes' attributes.
#' @noRd
utf8_attribute_names <- function(attribute_names) {
  attribute_names <- utf8_strings(attribute_names, function(k) {
    paste0("the name of attribute ", k)
  })
  given <- attribute_names[nzchar(attribute_names)]
  if (anyDuplicated(given)) {
    stop(ergmkit_error(
      "attribute `", given[anyDuplicated(given)], "` is given twice"
    ))
  }
  attribute_names
}

#' Whether `x` is the empty argument, as in a call written `f(a, )`
#' @noRd
is_missing_argument <- function(x) identical(x, quote(expr = ))

#' Whether `x` is a formula, a call of `~` with one side (`~ terms`) or two
#' (`network ~ terms`), and no side missing
#' @noRd
is_formula <- function(x) {
  is.call(x) && identical(x[[1]], as.name("~")) && length(x) %in% 2:3 &&
    # by position: `[` on a formula fails on a missing side
    !any(vapply(
      seq_along(x)[-1], function(side) is_missing_argument(x[[side]]),
      logical(1)
    ))
}

#' The terms of a formula's right-hand side, split before any is evaluated:
#' a sum with a missing operand is an error, also within parentheses, though
#' a term in parentheses stays one term
#' @noRd
rhs_terms <- function(formula) {
  split_sum <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) {
      if (is_missing_argument(e[[2]]) || is_missing_argument(e[[3]])) {
        stop(ergmkit_error(
          "a sum with a missing operand: ", deparse1(formula)
        ))
      }
      return(c(split_sum(e[[2]]), split_sum(e[[3]])))
    }
    is_group <- is.call(e) && identical(e[[1]], as.name("(")) &&
      length(e) == 2 && !is_missing_argument(e[[2]])
    # the group's sums are checked; the group itself stays as written
    if (is_group) split_sum(e[[2]])
    list(e)
  }
  split_sum(formula[[length(formula)]])
}

#' Stops unless `formula` is a model formula of sound structure: `~ terms` or
#' `network ~ terms`, no side missing and no sum missing an operand. Nothing
#' in it is evaluated.
#' @noRd
check_model_formula <- function(formula) {
  if (!is_formula(formula)) {
    stop(ergmkit_error(
      "`formula` must be a formula (`~ terms` or `network ~ terms`, no side ",
      "missing), not ", deparse1(formula)
    ))
  }
  rhs_terms(formula)
  invisible(formula)
}

#' Stops unless `constraints` is `NULL` or a constraints formula of sound
#' structure: `~ constraints` or `"proposal" ~ constraints`, no side missing
#' and no sum missing an operand. Nothing in it is evaluated.
#' @noRd
check_constraints_formula <- function(constraints) {
  if (is.null(constraints)) {
    return(invisible(NULL))
  }
  if (!is_formula(constraints)) {
    stop(ergmkit_error(
      "`constraints` must be NULL or a formula (`~ constraints` or ",
      "`\"proposal\" ~ constraints`, no side missing), not ",
      deparse1(constraints)
    ))
  }
  rhs_terms(constraints)
  invisible(constraints)
}

#' A constraints formula as a one-sided formula of its constraints, checked
#' as ergm takes it: `~ constraints`, or `"proposal" ~ constraints`, whose
#' left-hand side evaluates to the name of one of ergm's proposals. That name
#' chooses ergm's sampler, not the engine's: it is dropped. The structure is
#' checked before the proposal is evaluated.
#'
#' @param constraints `NULL`, or a constraints formula.
#' @noRd
constraint_formula <- function(constraints) {
  check_constraints_formula(constraints)
  if (is.null(constraints)) {
    return(NULL)
  }
  if (length(constraints) == 2) {
    return(constraints)
  }
  env <- environment(constraints)
  proposal <- tryCatch(
    eval(constraints[[2]], env %||% emptyenv()),
    error = function(e) e
  )
  is_proposal_name <- is.character(proposal) && length(proposal) == 1 &&
    !is.na(proposal)
  if (!is_proposal_name) {
    stop(ergmkit_error(
      "`constraints`: a left-hand side must be one string, the name of ",
      "ergm's proposal, not ", deparse1(constraints[[2]]),
      if (inherits(proposal, "error")) {
        paste0(" (", conditionMessage(proposal), ")")
      }
    ))
  }
  one_sided <- call("~", constraints[[3]])
  if (is.null(env)) one_sided else stats::as.formula(one_sided, env = env)
}

#' The signatures of the supported ergm terms (ergm 4), to match their
#' arguments as ergm does
#' @noRd
term_signatures <- list(
  edges = function() NULL,
  nodematch = function(attr, diff = FALSE, keep = NULL, levels = NULL) NULL,
  nodefactor = function(attr, base = 1, levels = -1) NULL,
  nodemix = function(attr, base = NULL, b1levels = NULL, b2levels = NULL,
                     levels = NULL, levels2 = -1) {
    NULL
  },
  nodecov = function(attr) NULL,
  absdiff = function(attr, pow = 1) NULL,
  concurrent = function(by = NULL, levels = NULL) NULL,
  degrange = function(from, to = Inf, by = NULL, homophily = FALSE,
                      levels = NULL) {
    NULL
  },
  isolates = function() NULL
)

#' The name of a term or constraint, written as a name or a call of a name:
#' `NULL` for anything else (a number, `NULL`, `ergm::nodefactor(...)`)
#'
#' @param term The term or constraint, as written in the formula.
#' @noRd
call_name <- function(term) {
  head <- if (is.call(term)) term[[1]] else term
  if (is.name(head)) as.character(head)
}

#' The signature of ergm's `blocks()` constraint (ergm 4.12), to match its
#' arguments as ergm does
#' @noRd
blocks_signature <- function(attr = NULL, b1levels = NULL, b2levels = NULL,
                             levels = NULL, levels2 = FALSE) {
  NULL
}

#' The arguments of a term or constraint, matched to its signature as ergm
#' matches them and evaluated
#'
#' @param signature A function with the arguments of the term or constraint.
#' @param term_call The term or constraint, a call.
#' @param env The formula's environment, to evaluate the arguments.
#' @param unsupported A function of the reason, raising the term's error.
#' @noRd
matched_arguments <- function(signature, term_call, env, unsupported) {
  matched <- tryCatch(
    match.call(signature, term_call),
    error = function(e) unsupported(paste0(" (", conditionMessage(e), ")"))
  )
  is_required <- vapply(
    formals(signature), function(default) identical(default, quote(expr = )),
    logical(1)
  )
  required <- names(is_required)[is_required]
  absent <- setdiff(required, names(matched))
  if (length(absent)) {
    unsupported(paste0(" (missing argument: ", toString(absent), ")"))
  }
  arguments <- tryCatch(
    lapply(as.list(matched)[-1], eval, envir = env),
    error = function(e) unsupported(paste0(" (", conditionMessage(e), ")"))
  )
  is_null <- vapply(arguments[required], is.null, logical(1))
  if (any(is_null)) {
    unsupported(paste0(" (", toString(required[is_null]), ": NULL)"))
  }
  arguments
}

#' One term of a formula, compiled: `term`, its spec; `attribute`, the
#' attribute it reads, if any, and `kind`, how it reads it (`"categorical"` or
#' `"numeric"`)
#'
#' @param term The term, a call or a name.
#' @param env The formula's environment, to evaluate the term's arguments.
#' @param levels_of A function of an attribute's name, its levels.
#' @noRd
compile_term <- function(term, env, levels_of) {
  written <- term
  unsupported <- function(why = "") {
    stop(ergmkit_error("unsupported term: ", deparse1(written), why))
  }
  if (identical(call_name(term), "offset")) {
    is_one_term <- length(term) == 2 && !nzchar(names(term)[2] %||% "")
    if (!is_one_term) {
      unsupported(" (offset() takes one term and no other argument)")
    }
    term <- term[[2]]
  }
  name <- call_name(term)
  signature <- if (!is.null(name)) term_signatures[[name]]
  if (is.null(signature)) unsupported()
  term_call <- if (is.call(term)) term else as.call(list(term))
  arguments <- matched_arguments(signature, term_call, env, unsupported)
  is_given <- function(argument) !is.null(arguments[[argument]])
  # A missing flag and an invalid flag have different meanings.
  is_set <- function(argument) {
    if (!argument %in% names(arguments)) {
      return(FALSE)
    }
    value <- arguments[[argument]]
    if (!is.logical(value) || length(value) != 1 || is.na(value)) {
      unsupported(paste0(" (", argument, ": TRUE or FALSE)"))
    }
    value
  }
  attribute <- if (is_given("attr")) {
    attribute_name(arguments[["attr"]], unsupported)
  }
  reading <- function(term_spec, kind) {
    list(term = term_spec, attribute = attribute, kind = kind)
  }
  switch(name,
    edges = list(term = list(term = "edges")),
    nodematch = {
      if (is_given("keep")) unsupported(" (keep: use levels)")
      term_spec <- list(term = "nodematch", attr = attribute)
      selection <- arguments[["levels"]]
      all_levels <- levels_of(attribute)
      selected <- select_levels(selection, all_levels, unsupported)
      if (is_set("diff")) {
        # Keep a statistic per level so spec_coefs() can fill dropped ones.
        term_spec$diff <- TRUE
      } else if (!identical(selected, all_levels)) {
        term_spec$levels <- as.list(level_labels(selected))
      }
      reading(term_spec, "categorical")
    },
    nodefactor = {
      if (is.list(arguments[["levels"]])) unsupported(" (grouped levels)")
      levels_of(attribute)
      reading(list(term = "nodefactor", attr = attribute), "categorical")
    },
    nodemix = {
      if (is_given("b1levels") || is_given("b2levels")) {
        unsupported(" (bipartite levels)")
      }
      levels2 <- arguments[["levels2"]]
      if (is.character(levels2) || is.matrix(levels2)) {
        unsupported(" (grouped levels2)")
      }
      levels_of(attribute)
      reading(list(term = "nodemix", attr = attribute), "categorical")
    },
    nodecov = reading(list(term = "nodecov", attr = attribute), "numeric"),
    absdiff = {
      pow <- arguments[["pow"]] %||% 1
      if (!is.numeric(pow) || length(pow) != 1 || !is.finite(pow)) {
        unsupported(" (pow: one finite number)")
      }
      term_spec <- list(term = "absdiff", attr = attribute)
      if (pow != 1) term_spec$pow <- pow
      reading(term_spec, "numeric")
    },
    concurrent = {
      if (is_given("by")) unsupported(" (by an attribute)")
      list(term = list(term = "concurrent"))
    },
    degrange = {
      from <- arguments[["from"]]
      to <- arguments[["to"]] %||% Inf
      is_unbounded <- is.numeric(to) && length(to) == 1 && !is.na(to) &&
        to == Inf
      is_by <- is_given("by") || is_set("homophily")
      if (length(from) != 1 || !is_unbounded || is_by) {
        unsupported(" (one `from`, to = Inf, no `by`)")
      }
      is_whole <- is.numeric(from) && !is.na(from) && from == trunc(from) &&
        from >= 0 && from <= .Machine$integer.max
      if (!is_whole) {
        stop(ergmkit_error(
          "degrange(): `from` must be one whole number from 0 to 2147483647, ",
          "got ", deparse1(from)
        ))
      }
      list(term = list(term = "degrange", from = as.integer(from)))
    },
    isolates = list(term = list(term = "isolates"))
  )
}

#' An attribute's name, given as a string or as a one-variable formula
#'
#' @param attribute The term's `attr` argument.
#' @param unsupported A function of the reason, raising the term's error.
#' @noRd
attribute_name <- function(attribute, unsupported) {
  if (is.character(attribute) && length(attribute) == 1) {
    return(attribute)
  }
  is_one_variable <- inherits(attribute, "formula") &&
    length(attribute) == 2 && is.name(attribute[[2]])
  if (is_one_variable) {
    return(as.character(attribute[[2]]))
  }
  unsupported(" (attribute: a name, or a formula of one variable)")
}

#' The labels of levels, as a spec saves them: R's text of each, a number's
#' with `.` as decimal mark and no padding, the text the engine matches
#' values against
#'
#' @param levels An attribute's levels, or some of them.
#' @noRd
level_labels <- function(levels) {
  if (!is.numeric(levels)) {
    return(as.character(levels))
  }
  old <- options(OutDec = ".")
  on.exit(options(old))
  trimws(as.character(levels))
}

#' The labels a spec saves for numbers, in fixed and in scientific notation
#'
#' @param numbers Numbers, none missing.
#' @return A list: `numbers`, and their labels, `fixed` and `scientific`.
#' @noRd
number_labels <- function(numbers) {
  written_with <- function(scipen) {
    old <- options(scipen = scipen)
    on.exit(options(old))
    level_labels(numbers)
  }
  list(
    numbers = numbers, fixed = written_with(999),
    scientific = written_with(-9)
  )
}

#' Select levels by position or by label
#'
#' `NULL` keeps every level. Logical vectors select by position; positive
#' numbers keep positions and negative numbers drop them. Strings and values
#' in `I()` are matched to level labels. Missing or unknown levels, factors
#' outside `I()`, and invalid positions are errors.
#'
#' @param selection The selection, as a term's `levels` argument.
#' @param all_levels The attribute's levels, sorted.
#' @param unsupported A function of the reason, raising the term's error.
#' @noRd
select_levels <- function(selection, all_levels, unsupported) {
  if (is.null(selection)) {
    return(all_levels)
  }
  match_labels <- inherits(selection, "AsIs")
  if (is.factor(selection) && !match_labels) {
    unsupported(" (levels as a factor: wrap in I() to match its labels)")
  }
  has_level_values <- is.character(selection) || is.numeric(selection) ||
    is.logical(selection) || is.factor(selection)
  if (!has_level_values || !is.null(dim(selection))) {
    unsupported(" (levels must be a character, numeric or logical vector)")
  }
  if (anyNA(selection)) unsupported(" (levels with NA)")
  if (!match_labels && is.logical(selection)) {
    if (length(selection) > max(1L, length(all_levels))) {
      unsupported(" (levels: logical selection longer than the levels)")
    }
    return(if (length(all_levels)) all_levels[selection] else all_levels)
  }
  if (!match_labels && is.numeric(selection)) {
    n_levels <- length(all_levels)
    is_position <- selection == trunc(selection) & abs(selection) >= 1 &
      abs(selection) <= n_levels
    if (!all(is_position) || (any(selection > 0) && any(selection < 0))) {
      unsupported(paste0(
        " (levels: positions from 1 to ", n_levels, ", or their negatives)"
      ))
    }
    return(all_levels[selection])
  }
  values <- as.character(selection)
  positions <- if (is.numeric(all_levels)) {
    numeric_label_positions(values, all_levels, unsupported)
  } else {
    match(values, as.character(all_levels))
  }
  if (anyNA(positions)) {
    unknown <- unique(values[is.na(positions)])
    unsupported(paste0(" (levels: not a level: ", toString(unknown), ")"))
  }
  all_levels[positions]
}

#' The positions of labels among numeric levels written as R writes them
#' under one `scipen`, in whatever session the labels were written: labels
#' that no single setting writes together are an error, not a mix of
#' notations
#'
#' @param labels The labels, strings.
#' @param numeric_levels The attribute's levels, numbers.
#' @param unsupported A function of the reason, raising the term's error.
#' @return The labels' positions; an error for a label of no level.
#' @noRd
numeric_label_positions <- function(labels, numeric_levels, unsupported) {
  written_with <- function(scipen) {
    old <- options(scipen = scipen)
    on.exit(options(old))
    trimws(as.character(numeric_levels))
  }
  fixed <- written_with(999)
  scientific <- written_with(-9)
  # R writes a level in fixed notation once scipen reaches its width difference
  differences <- nchar(fixed) - nchar(scientific)
  settings <- unique(pmin(pmax(
    c(-9, differences - 1, differences, differences + 1, 999), -9
  ), 999))
  for (scipen in settings) {
    positions <- match(labels, written_with(scipen))
    if (!anyNA(positions)) {
      return(positions)
    }
  }
  unknown <- unique(labels[!labels %in% c(fixed, scientific)])
  if (length(unknown)) {
    unsupported(paste0(" (levels: not a level: ", toString(unknown), ")"))
  }
  unsupported(paste0(
    " (levels: ", toString(labels), " are written in different ",
    "notations, as no session writes them together)"
  ))
}

#' The `blocks()` terms of a constraints formula, compiled as `compile_term()`
#' compiles terms: `term` is the block's spec, `positions` its pairs of
#' levels as positions among the attribute's levels
#'
#' @param constraints `NULL`, or a formula of `blocks()` terms
#'   (`constraint_formula()`).
#' @param levels_of A function of an attribute's name, its levels.
#' @noRd
compile_blocks <- function(constraints, levels_of) {
  constraints <- constraint_formula(constraints)
  if (is.null(constraints)) {
    return(list())
  }
  blocks <- list()
  for (constraint in rhs_terms(constraints)) {
    # `.` alone is no constraint; `.()` is a call, refused below
    if (identical(constraint, as.name("."))) next
    name <- call_name(constraint)
    unsupported <- function(why = "") {
      stop(ergmkit_error("unsupported constraint: ", deparse1(constraint), why))
    }
    if (!identical(name, "blocks")) unsupported()
    arguments <- matched_arguments(
      blocks_signature, constraint, environment(constraints), unsupported
    )
    if (!is.null(arguments[["b1levels"]] %||% arguments[["b2levels"]])) {
      unsupported(" (bipartite levels)")
    }
    attribute <- attribute_name(arguments[["attr"]], unsupported)
    selected <- select_levels(
      arguments[["levels"]],
      levels_of(attribute),
      function(why) stop(ergmkit_error("blocks(): levels", why))
    )
    # the pairs of selected levels (row <= col, by col), as ergm lists them;
    # none for no level, and `levels2` is still checked against them
    level_pairs <- do.call(rbind, lapply(seq_along(selected), function(j) {
      cbind(seq_len(j), j)
    })) %||% matrix(integer(), ncol = 2)
    # omitted, no pair; NULL, every pair
    levels2 <- if ("levels2" %in% names(arguments)) {
      arguments[["levels2"]]
    } else {
      FALSE
    }
    is_pair_selection <- is.null(levels2) || (
      (is.logical(levels2) || is.numeric(levels2)) &&
        !inherits(levels2, "AsIs") && is.null(dim(levels2))
    )
    if (!is_pair_selection) {
      unsupported(" (levels2: NULL, logicals or positions of level pairs)")
    }
    level_pairs <- level_pairs[select_levels(
      levels2,
      seq_len(nrow(level_pairs)),
      function(why) stop(ergmkit_error("blocks(): levels2", why))
    ), , drop = FALSE]
    if (!nrow(level_pairs)) next
    selected_labels <- level_labels(selected)
    pairs <- lapply(seq_len(nrow(level_pairs)), function(k) {
      as.list(selected_labels[level_pairs[k, ]])
    })
    blocks[[length(blocks) + 1]] <- list(
      term = list(attr = attribute, pairs = pairs),
      positions = matrix(
        match(selected, levels_of(attribute))[level_pairs],
        ncol = 2
      ),
      attribute = attribute,
      kind = "categorical"
    )
  }
  blocks
}

#' A function of an attribute's name, its levels: its sorted unique values,
#' as ergm takes them, found once
#'
#' @param node_attributes The nodes' attributes, a named list.
#' @noRd
attribute_levels_lookup <- function(node_attributes) {
  attribute_levels <- list()
  function(name) {
    if (is.null(attribute_levels[[name]])) {
      values <- node_attributes[[name]]
      if (is.null(values)) {
        stop(ergmkit_error(
          "attribute `", name, "` is not among the nodes' attributes"
        ))
      }
      if (anyNA(values)) {
        stop(ergmkit_error("attribute `", name, "` has missing values"))
      }
      attribute_levels[[name]] <<- sort(unique(utf8_values(values, name)))
    }
    attribute_levels[[name]]
  }
}

#' A constraints formula whose `blocks()` arguments are evaluated once, and
#' written as values in its calls: every later reading selects the same pairs
#'
#' @param constraints `NULL`, or a formula of `blocks()` terms
#'   (`constraint_formula()`).
#' @noRd
frozen_constraints <- function(constraints) {
  constraints <- constraint_formula(constraints)
  if (is.null(constraints)) {
    return(NULL)
  }
  env <- environment(constraints)
  frozen_terms <- lapply(rhs_terms(constraints), function(constraint) {
    if (!identical(call_name(constraint), "blocks")) {
      return(constraint)
    }
    unsupported <- function(why = "") {
      stop(ergmkit_error("unsupported constraint: ", deparse1(constraint), why))
    }
    arguments <- matched_arguments(
      blocks_signature, constraint, env, unsupported
    )
    as.call(c(as.name("blocks"), arguments))
  })
  frozen <- Reduce(function(left, right) call("+", left, right), frozen_terms)
  stats::as.formula(call("~", frozen), env = env)
}

#' Stops unless a fit is one a spec represents: its network undirected, not
#' bipartite, without an edge in a dyad that a `blocks()` constraint fixes
#' (a spec's blocks are structural zeros); its blocks the same level pairs
#' on `node_attributes` as on the network, and fixing as many dyads as the
#' fit had fixed
#'
#' @param fit An `ergm` object.
#' @param constraints The fit's constraints, frozen (`frozen_constraints()`).
#' @param node_attributes The nodes' attributes given to [from_ergm()], or
#'   `NULL`.
#' @noRd
check_fitted_network <- function(fit, constraints, node_attributes) {
  network <- fit$network
  if (network::is.directed(network)) {
    stop(ergmkit_error(
      "the fit's network is directed: only undirected networks are supported"
    ))
  }
  if (network::is.bipartite(network)) {
    stop(ergmkit_error(
      "the fit's network is bipartite: only one-mode networks are supported"
    ))
  }
  fitted_attributes <- node_attribute_list(network)
  levels_of <- attribute_levels_lookup(fitted_attributes)
  blocks <- compile_blocks(constraints, levels_of)
  if (!is.null(node_attributes)) {
    given_blocks <- compile_blocks(
      constraints,
      attribute_levels_lookup(node_attribute_list(node_attributes))
    )
    block_specs <- function(compiled) lapply(compiled, `[[`, "term")
    if (!identical(block_specs(given_blocks), block_specs(blocks))) {
      stop(ergmkit_error(
        "blocks() selects other level pairs on `node_attributes` than on ",
        "the fit's network: give attributes with the fit's levels"
      ))
    }
  }
  edgelist <- network::as.edgelist(network)
  for (block in blocks) {
    codes <- match(
      fitted_attributes[[block$attribute]], levels_of(block$attribute)
    )
    tails <- codes[edgelist[, 1]]
    heads <- codes[edgelist[, 2]]
    for (k in seq_len(nrow(block$positions))) {
      first <- block$positions[k, 1]
      second <- block$positions[k, 2]
      is_blocked <- (tails == first & heads == second) |
        (tails == second & heads == first)
      if (any(is_blocked)) {
        pair <- block$term$pairs[[k]]
        edge <- edgelist[which(is_blocked)[1], ]
        stop(ergmkit_error(
          "blocks() on `", block$attribute, "` fixes the dyads between levels ",
          pair[[1]], " and ", pair[[2]], " at their observed state, but the ",
          "fit's network has the edge (", edge[1], ", ", edge[2], ") among ",
          "them: a spec's blocks are structural zeros, so only blocks of ",
          "absent dyads are supported"
        ))
      }
    }
  }
  n_info_dyads <- fit$info$n_info_dyads
  if (is.numeric(n_info_dyads) && !isTRUE(fit$info$obs)) {
    n_nodes <- network::network.size(network)
    n_free <- n_nodes * (n_nodes - 1) / 2 -
      n_blocked_dyads(blocks, fitted_attributes, levels_of)
    if (n_free != n_info_dyads) {
      stop(ergmkit_error(
        "the fit left ", n_info_dyads, " dyads free, its constraints ",
        "evaluated now leave ", n_free, ": they no longer select the dyads ",
        "the fit fixed (their arguments changed since the fit?)"
      ))
    }
  }
}

#' The number of dyads that compiled `blocks()` fix among the nodes
#'
#' @param blocks Blocks, as `compile_blocks()` returns them.
#' @param node_attributes The nodes' attributes, a named list.
#' @param levels_of The function of an attribute's name, its levels, that
#'   compiled the blocks.
#' @noRd
n_blocked_dyads <- function(blocks, node_attributes, levels_of) {
  if (!length(blocks)) {
    return(0)
  }
  blocked_names <- unique(vapply(blocks, `[[`, "", "attribute"))
  codes <- lapply(blocked_names, function(name) {
    match(node_attributes[[name]], levels_of(name))
  })
  names(codes) <- blocked_names
  # nodes of the same levels on every blocked attribute: one type
  node_types <- do.call(paste, unname(codes))
  is_first <- !duplicated(node_types)
  type_sizes <- as.double(tabulate(match(node_types, node_types[is_first])))
  type_codes <- lapply(codes, `[`, is_first)
  is_blocked <- function(i, j) {
    any(vapply(blocks, function(block) {
      a <- type_codes[[block$attribute]][i]
      b <- type_codes[[block$attribute]][j]
      positions <- block$positions
      is_pair <- (positions[, 1] == a & positions[, 2] == b) |
        (positions[, 1] == b & positions[, 2] == a)
      any(is_pair)
    }, logical(1)))
  }
  n_blocked <- 0
  for (j in seq_along(type_sizes)) {
    for (i in seq_len(j)) {
      if (is_blocked(i, j)) {
        n_blocked <- n_blocked + if (i == j) {
          type_sizes[i] * (type_sizes[i] - 1) / 2
        } else {
          type_sizes[i] * type_sizes[j]
        }
      }
    }
  }
  n_blocked
}
