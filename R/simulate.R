#' STERGM time steps
#'
#' tergm's time step (`simulate(..., dynamic = TRUE)` on
#' `~ Form(formation) + Persist(persistence)`): discordTNT proposals and
#' tergm's adaptive number of them, by the Rust engine. With no persistence
#' model, the step simulates the formation model alone from the current
#' network, as for duration-1 networks (with `discordance_fraction = 0`). It
#' compiles the model ([compile_stergm()]), steps it and drops it.
#'
#' @param edgelist The current edges: a two-column matrix of 1-based node
#'   positions (row k of `node_attributes`), whole numbers, or `NULL` for
#'   none.
#' @param n_nodes The number of nodes: one whole number from 2 to 2147483647.
#' @param formation,persistence `ergmkit_spec`s ([ergm_spec()]);
#'   `persistence` `NULL` for none.
#' @param coef_formation,coef_persistence The coefficients of the formation
#'   and persistence models, one per statistic of their specs
#'   ([spec_coefs()]); -Inf for structural zeros. Numbers: an integer or
#'   double vector without a class. `coef_persistence` is `NULL` without a
#'   persistence model.
#' @param node_attributes The nodes' attributes, raw values: a named list
#'   with those of every spec.
#' @param control [stergm_control()].
#' @param n_steps The number of time steps: one whole number from 1 to
#'   2147483647.
#' @param seed `NULL` to seed the engine from R's generator, or a whole number
#'   from 0 to 2^32 - 1; anything else is an error.
#' @return The edges after the steps, a sorted two-column matrix, with the
#'   number of MH proposals of each step as attribute `n_proposals`: integers,
#'   or doubles, all together, if a step has more than 2147483647.
#' @examples
#' node_attributes <- list(race = rep(c("B", "H", "W"), length.out = 100))
#' formation <- ergm_spec(~ edges + nodematch("race"), node_attributes)
#' persistence <- ergm_spec(~edges, node_attributes)
#' edgelist <- simulate_stergm(NULL, 100, formation, persistence,
#'   coef_formation = c(-5, 1), coef_persistence = 3,
#'   node_attributes = node_attributes, n_steps = 10, seed = 1
#' )
#' nrow(edgelist)
#' attr(edgelist, "n_proposals")
#' @export
simulate_stergm <- function(edgelist, n_nodes, formation, persistence = NULL,
                            coef_formation, coef_persistence = NULL,
                            node_attributes, control = stergm_control(),
                            n_steps = 1L, seed = NULL) {
  model <- compile_stergm(
    edgelist, n_nodes, formation, persistence, coef_formation,
    coef_persistence, node_attributes, control
  )
  compiled_step(model, n_steps, seed)
}

#' Exact draws from a dyad-independent ERGM
#'
#' Every dyad is an edge independently, with its probability under the model.
#'
#' By types, the levels of the attributes that the model reads may make at
#' most 2,048 combinations: more is an `ergmkit_error`, and the draw by
#' thinning has no such limit.
#'
#' @inheritParams simulate_stergm
#' @param spec An `ergmkit_spec` of dyad-independent terms ([ergm_spec()]).
#' @param coef Its coefficients, one per statistic ([spec_coefs()]): numbers,
#'   an integer or double vector without a class.
#' @param method `"thinning"` (by Poisson thinning, any attributes) or
#'   `"types"` (by node types, categorical attributes only). Omitting `method`
#'   selects `"thinning"`; explicitly passing `NULL` raises an `ergmkit_error`.
#' @return The edges, a sorted two-column matrix.
#' @seealso The two draws, and which is faster when:
#'   `r wiki_link("Exact draws", "06-Exact-draws.md")`, in ergmkit's wiki.
#' @examples
#' node_attributes <- list(race = rep(c("B", "H", "W"), length.out = 100))
#' spec <- ergm_spec(~ edges + nodematch("race"), node_attributes)
#' by_thinning <- simulate_exact(100, spec, c(-4, 1), node_attributes, seed = 1)
#' head(by_thinning)
#' by_types <- simulate_exact(100, spec, c(-4, 1), node_attributes, "types",
#'   seed = 1
#' )
#' nrow(by_types)
#' @export
simulate_exact <- function(n_nodes, spec, coef, node_attributes,
                           method = "thinning", seed = NULL) {
  # `exact = NULL` would make the control tergm's chain
  if (!is_one_string(method)) {
    stop(ergmkit_error("`method` must be one string, not ", deparse1(method)))
  }
  model <- compile_stergm(
    NULL, n_nodes, spec, NULL, coef, NULL, node_attributes,
    stergm_control(exact = method)
  )
  draw <- compiled_step(model, 1L, seed)
  attr(draw, "n_proposals") <- NULL
  draw
}
