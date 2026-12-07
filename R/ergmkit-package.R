#' ergmkit: simulation of ERGMs and STERGMs with the Rust engine ergmkit
#'
#' The statnet side of the Rust crate ergmkit, which simulates
#' exponential-family random graph models (ERGMs) and separable temporal ERGMs
#' (STERGMs). ergm formulas and fits become model specs ([ergm_spec()],
#' [from_ergm()], [spec_coefs()]). The specs then drive tergm's time step
#' ([simulate_stergm()], [compile_stergm()]) and exact draws from
#' dyad-independent models ([simulate_exact()]), on edgelists, so that any
#' simulator (an EpiModel network step, for one) can call them.
#'
#' @section Model specs:
#' A spec is the language-agnostic description the crate builds its models
#' from: a list on the R side, sent to Rust as JSON (`ergmkit::ModelSpec`). It
#' keeps every level of every term. The R side only parses formulas and finds
#' the attributes' levels; the statistics' names, the matching of coefficients
#' and the checks are the crate's, shared by every binding.
#'
#' @section Simulation:
#' A simulation compiles its model once ([compile_stergm()]). Between steps it
#' passes the population and network now ([compiled_sync()]: the model finds
#' what changed) and new coefficients ([compiled_set_coefs()]). Attribute
#' values go to Rust raw, coded there with the levels kept at compilation.
#' The one-call simulations ([simulate_stergm()], [simulate_exact()]) compile
#' a model, step it and drop it; a kept model runs their chains for the same
#' inputs and seeds. Random numbers come from the engine's own generator,
#' seeded from R's (`set.seed()` makes a run reproducible) unless `seed` is
#' given.
#'
#' @section Errors:
#' An input refused, by the R side or by the engine, raises an `ergmkit_error`
#' condition whose message names what is wrong.
#'
#' @section Abbreviations:
#' - ERGM: exponential-family random graph model;
#' - STERGM: separable temporal ERGM, made of a formation model and a
#'   persistence model;
#' - MCMC: Markov chain Monte Carlo;
#' - MH: Metropolis-Hastings, the MCMC algorithm of a time step;
#' - TNT: tie/no-tie, the proposal that picks an edge or a non-edge with equal
#'   probability, which tergm's discordTNT proposal builds on.
#'
#' @keywords internal
#' @useDynLib ergmkit, .registration = TRUE
"_PACKAGE"
