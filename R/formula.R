#' The nodes' attributes as a named list
#'
#' @param x A named list, a data frame, or a `network` or `networkLite`
#'   object.
#' @noRd
node_attribute_list <- function(x) {
  if (inherits(x, "network")) {
    attribute_names <- network::list.vertex.attributes(x)
    attribute_values <- lapply(attribute_names, function(name) {
      network::get.vertex.attribute(x, name)
    })
    return(stats::setNames(attribute_values, attribute_names))
  }
  as.list(x)
}

#' The terms of a formula's right-hand side
#' @noRd
rhs_terms <- function(formula) {
  split_sum <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) {
      c(split_sum(e[[2]]), split_sum(e[[3]]))
    } else {
      list(e)
    }
  }
  split_sum(formula[[length(formula)]])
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
  absent <- setdiff(names(is_required)[is_required], names(matched))
  if (length(absent)) {
    unsupported(paste0(" (missing argument: ", toString(absent), ")"))
  }
  tryCatch(
    lapply(as.list(matched)[-1], eval, envir = env),
    error = function(e) unsupported(paste0(" (", conditionMessage(e), ")"))
  )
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
  if (is.call(term) && identical(term[[1]], as.name("offset"))) {
    is_one_term <- length(term) == 2 && !nzchar(names(term)[2] %||% "")
    if (!is_one_term) {
      stop(ergmkit_error(
        "unsupported term: ", deparse1(term),
        " (offset() takes one term and no other argument)"
      ))
    }
    term <- term[[2]]
  }
  name <- if (is.call(term)) as.character(term[[1]]) else as.character(term)
  unsupported <- function(why = "") {
    stop(ergmkit_error("unsupported term: ", deparse1(term), why))
  }
  signature <- term_signatures[[name]]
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
        term_spec$levels <- as.list(as.character(selected))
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
  positions <- match(values, as.character(all_levels))
  if (anyNA(positions)) {
    unknown <- unique(values[is.na(positions)])
    unsupported(paste0(" (levels: not a level: ", toString(unknown), ")"))
  }
  all_levels[positions]
}

#' The `blocks()` terms of a constraints formula, compiled as `compile_term()`
#' compiles terms: `term` is the block's spec
#'
#' @param constraints `NULL`, or a formula of `blocks()` terms.
#' @param levels_of A function of an attribute's name, its levels.
#' @noRd
compile_blocks <- function(constraints, levels_of) {
  if (is.null(constraints)) {
    return(list())
  }
  blocks <- list()
  for (constraint in rhs_terms(constraints)) {
    name <- if (is.call(constraint)) {
      as.character(constraint[[1]])
    } else {
      as.character(constraint)
    }
    if (name == ".") next
    unsupported <- function(why = "") {
      stop(ergmkit_error("unsupported constraint: ", deparse1(constraint), why))
    }
    if (name != "blocks") unsupported()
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
    if (!length(selected)) next
    # the pairs of selected levels (row <= col, by col), as ergm lists them
    level_pairs <- do.call(rbind, lapply(seq_along(selected), function(j) {
      cbind(seq_len(j), j)
    }))
    level_pairs <- level_pairs[select_levels(
      arguments[["levels2"]] %||% FALSE,
      seq_len(nrow(level_pairs)),
      function(why) stop(ergmkit_error("blocks(): levels2", why))
    ), , drop = FALSE]
    if (!nrow(level_pairs)) next
    level_labels <- as.character(selected)
    pairs <- lapply(seq_len(nrow(level_pairs)), function(k) {
      as.list(level_labels[level_pairs[k, ]])
    })
    blocks[[length(blocks) + 1]] <- list(
      term = list(attr = attribute, pairs = pairs),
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
      attribute_levels[[name]] <<- sort(unique(values))
    }
    attribute_levels[[name]]
  }
}

#' Stops unless a fit's network is one a spec represents: undirected, not
#' bipartite, and without an edge in a dyad that a `blocks()` constraint
#' fixes (a spec's blocks are structural zeros)
#'
#' @param network The fit's network.
#' @param constraints The fit's constraints formula.
#' @noRd
check_fitted_network <- function(network, constraints) {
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
  node_attributes <- node_attribute_list(network)
  blocks <- compile_blocks(
    constraints, attribute_levels_lookup(node_attributes)
  )
  edgelist <- network::as.edgelist(network)
  for (block in blocks) {
    values <- as.character(node_attributes[[block$attribute]])
    tails <- values[edgelist[, 1]]
    heads <- values[edgelist[, 2]]
    for (pair in block$term$pairs) {
      is_blocked <- (tails == pair[[1]] & heads == pair[[2]]) |
        (tails == pair[[2]] & heads == pair[[1]])
      if (any(is_blocked)) {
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
}
