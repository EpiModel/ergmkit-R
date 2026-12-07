## A small undirected network with categorical and numeric attributes, and some
## edges, for comparisons with ergm
test_network <- function(n_nodes = 60, n_edges = 70, seed = 1) {
  set.seed(seed)
  node_attributes <- list(
    race = sample(c("B", "H", "W"), n_nodes, TRUE),
    grp = sample(1:4, n_nodes, TRUE),
    age = round(runif(n_nodes, 15, 65), 1)
  )
  pairs <- t(combn(n_nodes, 2))
  edgelist <- pairs[sort(sample(nrow(pairs), n_edges)), ]
  list(
    n_nodes = n_nodes, node_attributes = node_attributes, edgelist = edgelist
  )
}

as_network <- function(x) {
  nw <- network::network.initialize(x$n_nodes, directed = FALSE)
  for (name in names(x$node_attributes)) {
    nw <- network::set.vertex.attribute(nw, name, x$node_attributes[[name]])
  }
  network::add.edges(nw, x$edgelist[, 1], x$edgelist[, 2])
}

## ergm's statistics of the one-sided formula `full` on the network of
## `edgelist`
ergm_stats <- function(full, x, edgelist) {
  formula_env <- new.env()
  formula_env$net <- as_network(list(
    n_nodes = x$n_nodes, node_attributes = x$node_attributes,
    edgelist = edgelist
  ))
  formula <- stats::update(full, net ~ .)
  environment(formula) <- formula_env
  summary(formula)
}
