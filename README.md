# ergmkit (R)

R package for the Rust crate [ergmkit](https://github.com/EpiModel/ergmkit), its statnet side: tergm's STERGM time step and exact
draws from dyad-independent ERGMs, from ergm formulas and fits, with the engine's speed.

- **Formulas and fits become model specs** (`ergm_spec()`, `from_ergm()`). A spec is the
  language-agnostic description the engine builds its model from: the terms, every level kept, and each
  attribute's levels in code order. It is JSON (`spec_json()`, `read_spec()`, `parse_spec()`), the same in every
  binding.
- **Coefficients map by name** (`spec_coefs()`): ergm's names, `offset()` stripped; the levels a fit dropped
  get 0.
- **Simulation on edgelists.** A model is compiled once (`compile_stergm()`) and stepped (`compiled_step()`).
  Between steps, `compiled_sync()` brings it to the population and network now (departures, arrivals,
  attributes, edges) and `compiled_set_coefs()` gives it new coefficients; `summary()` says its state.
  `simulate_stergm()` and `simulate_exact()` compile, step and drop a model in one call; `change_stats()`
  evaluates a spec's statistics. The engine's random numbers are seeded from R's, so `set.seed()` makes runs
  reproducible. Every input error, the R side's and the engine's, is an `ergmkit_error` condition.
- **How many proposals a step needs** (`calibrate_proposals()`): measured once per model, from its network,
  by independent steps at a ladder of numbers per node against a long reference, compared on their formations
  and dissolutions. The result goes to `stergm_control(per_node = )` or `compiled_set_control()`. The crate's
  wiki has a tutorial on the stopping rules (`src/rust/ergmkit/docs/wiki/12-Stopping-rules.md`).

## Install

Needs R >= 4.4 and cargo (rustc >= 1.85); cargo fetches the crates.io dependencies (extendr-api, serde_json,
rand_xoshiro and the crate's own) at the first build.

```r
remotes::install_github("EpiModel/ergmkit-R")
```

or, from a clone, `R CMD INSTALL .` (or `R CMD build .` then install the tarball). `CARGO_BUILD_JOBS` sets
cargo's jobs (1 by default).

## Layout

| | |
|---|---|
| `R/` | specs (`spec.R`) from formulas (`formula.R`); controls (`control.R`); compiled models (`compiled.R`), their calibration (`calibration.R`) and one-call simulations (`simulate.R`); the calls to Rust (`engine.R`) |
| `inst/extdata/` | `spec-example.json`, a copy of the crate's reference example of the model spec |
| `src/rust/` | the package's Rust crate (extendr): specs, controls and calibrations as JSON to the engine, attributes coded (`levels.rs`), edgelists in and out |
| `src/rust/ergmkit/` | the ergmkit crate, a git subtree of github.com/EpiModel/ergmkit (squashed), so a tarball is self-contained |
| `tests/testthat/` | against ergm: names and change statistics of every term; draws, steps, inputs; recorded reference draws |

The crate is updated from, and its changes go back to, its own repository:

```sh
git subtree pull --prefix=src/rust/ergmkit ergmkit main --squash
git subtree push --prefix=src/rust/ergmkit ergmkit main     # changes to the crate made here
```

(remote `ergmkit` = `git@github.com:EpiModel/ergmkit.git`). Commit changes to the crate separately from
the package's.

## Example

```r
library(ergmkit)
n_nodes <- 1000
node_attributes <- list(race = sample(c("B", "H", "W"), n_nodes, TRUE), age = runif(n_nodes, 18, 65))

formation <- ergm_spec(~ edges + nodematch("race") + nodefactor("race") + absdiff("age") + concurrent,
                       node_attributes)
persistence <- ergm_spec(~ edges, node_attributes)
formation$names
#> "edges" "nodematch.race" "nodefactor.race.B" "nodefactor.race.H" "nodefactor.race.W" "absdiff.age" "concurrent"

coef_formation <- spec_coefs(formation, c(edges = -10, nodematch.race = 0.5, nodefactor.race.H = 0.2,
                                          absdiff.age = -0.05, concurrent = -0.5))
edgelist <- NULL
for (week in 1:52) {
  edgelist <- simulate_stergm(edgelist, n_nodes, formation, persistence, coef_formation,
                              coef_persistence = log(25), node_attributes = node_attributes)
}
nrow(edgelist)
```

A simulation that steps a network as part of a larger model compiles it once and syncs it at each step:

```r
ids <- seq_len(n_nodes)
model <- compile_stergm(edgelist, n_nodes, formation, persistence, coef_formation, log(25), node_attributes,
                        ids = ids)
for (week in 1:4) {
  # ... the simulator's own step: departures, arrivals, attribute changes ...
  compiled_sync(model, ids, node_attributes, edgelist)
  edgelist <- compiled_step(model)
}
summary(model)
```

## Which sampler

The crate's wiki page [Choosing a sampler](src/rust/ergmkit/docs/wiki/13-Choosing-a-sampler.md) says which
sampler to use in which case, and why. In R, with `c` the `recommended_per_node` of `calibrate_proposals()` (also in `?stergm_control`):

| case | `stergm_control()` |
|---|---|
| parity with tergm | `stergm_control()`, or `as_stergm_control(tergm_control)` |
| persistence and formation dyad-independent | `separable = TRUE`: the step is exact, without proposals |
| persistence dyad-independent, formation dyad-dependent | `separable = TRUE, per_node = c` |
| persistence dyad-dependent | `per_node = c` |
| duration 1 (no persistence model), formation dyad-independent | `exact = "thinning"`, or `exact = "types"` for categorical attributes making few node types |
| duration 1, formation dyad-dependent | `per_node = c` (large), `discordance_fraction = 0` |

## The JSON model spec

The format is the crate's: see [ergmkit's README](https://github.com/EpiModel/ergmkit#the-model-spec-json)
for its reference (fields, terms, statistics and their names). This package provides specs from ergm formulas
and fits, and installs a copy of the crate's reference example, `examples/spec-example.json`, as
`system.file("extdata", "spec-example.json", package = "ergmkit")`. It is the spec of

```r
ergm_spec(~ edges + nodematch("age.grp", diff = TRUE) + nodefactor("race") +
            nodematch("race", levels = c("B", "H")) + nodemix("role.class") + nodecov("age") +
            absdiff("age", pow = 0.5) + concurrent + degrange(from = 3) + isolates,
          node_attributes, constraints = ~blocks("role.class", levels2 = c(1, 3)))
```

for nodes whose `age.grp` takes the values 1 to 5, `race` B, H and W, and `role.class` I, R and V
(`tests/testthat/test-example.R` checks both, and that the copy is the crate's file).

Every level is kept, so the example has 21 statistics, named as ergm names them (`spec$names`); a fit's
coefficients map onto them by name, and the levels it dropped get 0:

```r
spec <- read_spec(system.file("extdata", "spec-example.json", package = "ergmkit"))
n_nodes <- 500
node_attributes <- list(age.grp = sample(1:5, n_nodes, TRUE), race = sample(c("B", "H", "W"), n_nodes, TRUE),
                        role.class = sample(c("I", "R", "V"), n_nodes, TRUE), age = runif(n_nodes, 18, 65))
coef_formation <- spec_coefs(spec, c(edges = -9, nodematch.race = 0.5, absdiff0.5.age = -0.4, concurrent = -1,
                                     `deg3+` = -Inf))
persistence <- ergm_spec(~edges, node_attributes)
edgelist <- NULL
for (week in 1:52) {
  edgelist <- simulate_stergm(edgelist, n_nodes, spec, persistence, coef_formation, coef_persistence = log(19),
                              node_attributes = node_attributes)
}
```

## Simulators built on it

The package stops at statnet and the engine: specs from formulas and fits, and simulations that take and
return edgelists. A simulator that steps networks as part of a larger model calls these functions with its own
state. For EpiModel, that layer lives outside this package, in epimodel-libergm's `R/epimodel/ergmkit.R`, which
is meant to move into EpiModel. [docs/epimodelhiv-project.md](docs/epimodelhiv-project.md) says how to set up an
EpiModelHIV-p project with it. [docs/benchmark-epimodelhiv.md](docs/benchmark-epimodelhiv.md) compares its run time
with tergm's in EpiModelHIV-p. For a caller that maps a fit's coefficients at every step (they change, their names
do not), `spec_coef_index()` gives the positions once.

## What is supported

| | |
|---|---|
| terms | `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`, `nodecov`, `absdiff` (`pow`), `concurrent`, `degrange(from)`, `isolates`, in `offset()` or not |
| attributes | named by a string, or a formula of one variable (`~race`) |
| level selections | `levels`, `levels2`, `base`: the spec keeps every level; the statistics a fit dropped get 0 |
| constraints | `blocks(attr, levels, levels2)`, as structural zeros. In a STERGM step they are -Inf terms, so blocked dyads are proposed and rejected, where tergm's proposal skips them: the same target, other dynamics within a step |
| networks | undirected, not bipartite |

Anything else is an error that names the term, argument or constraint.

## Checks

- `tests/testthat`: names and change statistics equal ergm's for every term; coefficients by name, ergm fits;
  exact draws on target, by thinning and by types; blocks; reproducible STERGM steps; a calibration; input
  errors. `test-reference.R` pins reference draws of every entry point (seeds, edges, proposals, a
  calibration's flows): a change of the binding or a pull of the crate that alters a draw fails it.
- epimodel-libergm's `R/experiments/ergmkit-r-parity.R`: EpiModelHIV-p's three fits, compiled from their
  formulas by this package, give the same chains draw for draw as libergmrs's hand-written models (steps and
  exact draws).
