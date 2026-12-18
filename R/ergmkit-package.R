#' ergmkit: simulation of ERGMs and STERGMs with the Rust engine ergmkit
#'
#' The statnet side of the Rust crate ergmkit, which simulates
#' exponential-family random graph models (ERGMs) and separable temporal ERGMs
#' (STERGMs). ergm formulas and fits become model specs ([ergm_spec()],
#' [from_ergm()], [spec_coefs()]). The specs then drive tergm's time step
#' ([simulate_stergm()], [compile_stergm()]) and exact draws from
#' dyad-independent models ([simulate_exact()]), on edgelists, so that any
#' simulator can call them.
#'
#' @section Model specs:
#' A spec is the language-agnostic description the crate builds its models
#' from: a list on the R side, sent to Rust as JSON (`ergmkit::ModelSpec`). It
#' keeps every level of every term. The R side parses formulas, finds the
#' attributes' levels, names the statistics as ergm does and maps a fit's
#' coefficients onto them; the engine takes the coefficients in the spec's
#' order, and the checks are the crate's, shared by every binding.
#'
#' @section Simulation:
#' A simulation compiles its model once ([compile_stergm()]). Between steps it
#' passes the whole population and network now ([compiled_sync()]) and new
#' coefficients ([compiled_set_coefs()]). Attribute values go to Rust raw,
#' coded there with the levels kept at compilation.
#' The one-call simulations ([simulate_stergm()], [simulate_exact()]) compile
#' a model, step it and drop it; a kept model synced to the same inputs takes
#' the same draws from the same seed ([compile_stergm()] says what the order of
#' the edges changes). Random numbers come from the engine's own generator,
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
#' @seealso The engine's method, from its concepts to its samplers:
#'   `r wiki_link("ergmkit's wiki", "Home.md")`, at the version this package
#'   builds on.
#' @keywords internal
#' @useDynLib ergmkit, .registration = TRUE
"_PACKAGE"

#' The tag of the ergmkit version this package builds on (the one in
#' `src/rust/Cargo.lock`), to which the help pages link the crate's docs
#' @noRd
ergmkit_tag <- "v0.1.0"

#' A markdown link to a file of ergmkit's repository at `ergmkit_tag`, for
#' the help pages (inline R code in roxygen)
#'
#' @param text The link's text.
#' @param path The file's path in the repository, with an anchor if any.
#' @noRd
ergmkit_link <- function(text, path) {
  sprintf(
    "[%s](https://github.com/EpiModel/ergmkit/blob/%s/%s)",
    text, ergmkit_tag, path
  )
}

#' A markdown link to a page of ergmkit's wiki (`ergmkit_link()`)
#'
#' @param page The page's file, with an anchor if any.
#' @noRd
wiki_link <- function(text, page) {
  ergmkit_link(text, paste0("docs/wiki/", page))
}
