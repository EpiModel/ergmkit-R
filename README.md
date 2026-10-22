# ergmkit (R)

R package for the Rust crate [ergmkit](https://github.com/AdrienLeGuillou/ergmkit), its statnet side: tergm's STERGM time step and exact
draws from dyad-independent ERGMs, from ergm formulas and fits, with the engine's speed.

- **Formulas and fits become model specs** (`ergm_spec()`, `from_ergm()`). A spec is the
  language-agnostic description the engine builds its model from: the terms, every level kept, and each
  attribute's levels in code order. It is JSON (`spec_json()`, `read_spec()`), the same in every binding.
- **Coefficients map by name** (`spec_coefs()`): ergm's names, `offset()` stripped; the levels a fit dropped
  get 0.
- **Simulation on edgelists** (`simulate_stergm()`, `simulate_exact()`, `change_stats()`). Nothing is kept
  between calls; the engine's random numbers are seeded from R's, so `set.seed()` makes runs reproducible.

## Install

Needs cargo (rustc >= 1.85); cargo fetches the crates.io dependencies (extendr, serde) at the first build.

```r
remotes::install_github("AdrienLeGuillou/ergmkit-R")
```

or, from a clone, `R CMD INSTALL .` (or `R CMD build .` then install the tarball). `CARGO_BUILD_JOBS` sets
cargo's jobs (1 by default).

## Layout

| | |
|---|---|
| `R/` | formulas to specs (`spec.R`), simulation (`simulate.R`) |
| `inst/extdata/` | `spec-example.json`, an example model spec |
| `src/rust/` | the package's Rust crate (extendr): JSON specs to the engine, edgelists in and out |
| `src/rust/ergmkit/` | the ergmkit crate, a git subtree of github.com/AdrienLeGuillou/ergmkit (squashed), so a tarball is self-contained |
| `tests/testthat/` | against ergm: names and change statistics of every term; draws, steps, inputs |

The crate is updated from, and its changes go back to, its own repository:

```sh
git subtree pull --prefix=src/rust/ergmkit ergmkit main --squash
git subtree push --prefix=src/rust/ergmkit ergmkit main     # changes to the crate made here
```

(remote `ergmkit` = `git@github.com:AdrienLeGuillou/ergmkit.git`). Commit changes to the crate separately from
the package's.

## Example

```r
library(ergmkit)
n <- 1000
attrs <- list(race = sample(c("B", "H", "W"), n, TRUE), age = runif(n, 18, 65))

form <- ergm_spec(~ edges + nodematch("race") + nodefactor("race") + absdiff("age") + concurrent, attrs)
pers <- ergm_spec(~ edges, attrs)
form$names
#> "edges" "nodematch.race" "nodefactor.race.B" "nodefactor.race.H" "nodefactor.race.W" "absdiff.age" "concurrent"

coef_form <- spec_coefs(form, c(edges = -10, nodematch.race = 0.5, nodefactor.race.H = 0.2, absdiff.age = -0.05,
                                concurrent = -0.5))
el <- NULL
for (week in 1:52) el <- simulate_stergm(el, n, form, pers, coef_form, coef_pers = log(25), attrs = attrs)
nrow(el)
```

## The JSON model spec

A spec is plain JSON, the same in every language, so a model written from R can be read elsewhere and the other
way round. `inst/extdata/spec-example.json` (installed: `system.file("extdata", "spec-example.json", package =
"ergmkit")`) is the spec of

```r
ergm_spec(~ edges + nodematch("age.grp", diff = TRUE) + nodefactor("race") +
            nodematch("race", levels = c("B", "H")) + nodemix("role.class") + nodecov("age") +
            absdiff("age", pow = 0.5) + concurrent + degrange(from = 3) + isolates,
          attrs, constraints = ~blocks("role.class", levels2 = c(1, 3)))
```

for nodes whose `age.grp` takes the values 1 to 5, `race` B, H and W, and `role.class` I, R and V:

```json
{
  "ergmkit": 1,
  "attributes": [
    {"name": "age.grp", "levels": ["1", "2", "3", "4", "5"]},
    {"name": "race", "levels": ["B", "H", "W"]},
    {"name": "role.class", "levels": ["I", "R", "V"]},
    {"name": "age", "numeric": true}
  ],
  "terms": [
    {"term": "edges"},
    {"term": "nodematch", "attr": "age.grp", "diff": true},
    {"term": "nodefactor", "attr": "race"},
    {"term": "nodematch", "attr": "race", "levels": ["B", "H"]},
    {"term": "nodemix", "attr": "role.class"},
    {"term": "nodecov", "attr": "age"},
    {"term": "absdiff", "attr": "age", "pow": 0.5},
    {"term": "concurrent"},
    {"term": "degrange", "from": 3},
    {"term": "isolates"}
  ],
  "blocks": [
    {"attr": "role.class", "pairs": [["I", "I"], ["R", "R"]]}
  ]
}
```

| field | what |
|---|---|
| `ergmkit` | the format's version, 1 |
| `attributes` | the attributes the terms read, in the order their values are given: a categorical one with `levels`, the labels of its levels in code order (a node with code k has level `levels[k]`); a numeric one with `"numeric": true` |
| `terms` | the terms, in the order of the statistics; each takes only its own fields (anything else is an error) |
| `blocks` | optional: pairs of levels of an attribute whose dyads cannot be edges (structural zeros, not statistics) |

| term | fields | statistics |
|---|---|---|
| `edges`, `concurrent`, `isolates` | none | 1 |
| `nodematch` | `attr`; `diff: true` for one statistic per level, or `levels` (labels) for one over those levels | 1, or one per level |
| `nodefactor` | `attr` | one per level |
| `nodemix` | `attr` | one per pair of levels a ≤ b, ordered by b then a |
| `nodecov` | `attr`, numeric | 1 |
| `absdiff` | `attr`, numeric; `pow` (1 by default) | 1 |
| `degrange` | `from` (at least 1; `to` is infinite) | 1 |

Every level is kept, so the example has 21 statistics, named as ergm names them (`spec$names`); a fit's
coefficients map onto them by name, and the levels it dropped get 0:

```r
spec <- read_spec(system.file("extdata", "spec-example.json", package = "ergmkit"))
n <- 500
attrs <- list(age.grp = sample(1:5, n, TRUE), race = sample(c("B", "H", "W"), n, TRUE),
              role.class = sample(c("I", "R", "V"), n, TRUE), age = runif(n, 18, 65))
coef <- spec_coefs(spec, c(edges = -9, nodematch.race = 0.5, absdiff0.5.age = -0.4, concurrent = -1,
                           `deg3+` = -Inf))
pers <- ergm_spec(~edges, attrs)
el <- NULL
for (week in 1:52) el <- simulate_stergm(el, n, spec, pers, coef, coef_pers = log(19), attrs = attrs)
```

## Simulators built on it

The package stops at statnet and the engine: specs from formulas and fits, and simulations that take and
return edgelists. A simulator that steps networks as part of a larger model calls these functions with its own
state. For EpiModel, that layer lives outside this package, in epimodel-libergm's `R/epimodel/ergmkit.R`, which
is meant to move into EpiModel. For a caller that maps a fit's coefficients at every step (they change, their names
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
  exact draws on target, by thinning and by types; blocks; reproducible STERGM steps; input errors.
- epimodel-libergm's `R/experiments/ergmkit-r-parity.R`: EpiModelHIV-p's three fits, compiled from their
  formulas by this package, give the same chains draw for draw as libergmrs's hand-written models (steps and
  exact draws).
