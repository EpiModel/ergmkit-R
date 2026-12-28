# ergmkit 0.1.1

The R package now uses the Rust engine `ergmkit` [0.1.1](https://github.com/EpiModel/ergmkit/blob/v0.1.1/CHANGELOG.md).
Its interface and the reference draws are unchanged.

- **Faster exact draws by node types** when only the edges coefficient changes between steps, as when it follows the
  population's size. The engine's cache for these draws takes up to 64 MiB, from 32.
- **Seeded draws by node types** can, rarely, differ from version 0.1.0: the edges term is now added last to the
  linear predictor, which can change its last bit. The other samplers are unchanged.
- **Installation:** the source archive prepared for the Comprehensive R Archive Network (CRAN) includes the
  locked Rust dependencies, so Cargo can build offline. Builds from GitHub still use crates.io.
- **Toolchain:** source installation checks for Cargo and rustc 1.85 or later and reports their versions.
  Installing a precompiled package and running models require no Rust toolchain.
  On Windows, it refuses Rust 1.101 or later with GNU `ld` before 2.44 (Rtools 45 has 2.43.1): the package would
  install, then crash R. The message says how to build with Rust 1.100.1.
- **Attribution:** `DESCRIPTION` credits Rust contributors. `inst/COPYRIGHTS` lists the dependencies,
  copyright holders and license notices.

- **Citation:** the package has digital object identifiers (DOIs) on Zenodo:
  [10.5281/zenodo.25387915](https://doi.org/10.5281/zenodo.25387915) for the project, every version, and
  [10.5281/zenodo.25387916](https://doi.org/10.5281/zenodo.25387916) for version 0.1.0. `citation("ergmkit")`
  cites the project's DOI, with the year of the release's date, or of the build for a development version. The Rust
  engine keeps its own entry and DOI.

# ergmkit 0.1.0

The first release of the R package for the Rust crate ergmkit (0.1.0, from crates.io): tergm's STERGM time step
and exact draws from dyad-independent ERGMs, from ergm formulas and fits.

## What it does

- **Model specs** from ergm formulas and fits (`ergm_spec()`, `from_ergm()`), in the engine's language-agnostic
  JSON (`spec_json()`, `read_spec()`, `parse_spec()`), with a fit's coefficients mapped onto them by name
  (`spec_coefs()`, `spec_coef_index()`) and their change statistics, to check against ergm (`change_stats()`).
- **STERGM time steps on edgelists:** a model compiled once (`compile_stergm()`), brought to each step's
  population, network, coefficients and control (`compiled_sync()`, `compiled_set_coefs()`,
  `compiled_set_control()`) and stepped (`compiled_step()`), or one call (`simulate_stergm()`). The sampler is
  tergm's chain, the separable step or an exact draw at every step (`stergm_control()`, `as_stergm_control()`).
- **Exact draws** from dyad-independent ERGMs, by thinning or by node types (`simulate_exact()`).
- **The number of proposals per node** a model's steps need, measured once (`calibrate_proposals()`).

## Quick start

Ten seeded time steps of a STERGM on 100 nodes:

```r
library(ergmkit)
node_attributes <- list(race = rep(c("B", "H", "W"), length.out = 100))
formation <- ergm_spec(~ edges + nodematch("race"), node_attributes)
persistence <- ergm_spec(~edges, node_attributes)
edgelist <- simulate_stergm(NULL, 100, formation, persistence,
  coef_formation = c(-5, 1), coef_persistence = 3,
  node_attributes = node_attributes, n_steps = 10, seed = 1
)
nrow(edgelist)
```

More in the [README](https://github.com/EpiModel/ergmkit-R/blob/v0.1.0/README.md) and the help pages, from
`?ergmkit`. The engine's method is in
[ergmkit's wiki](https://github.com/EpiModel/ergmkit/blob/v0.1.0/docs/wiki/Home.md), at the version this package
builds on.

## Requirements

R 4.4 or later, and cargo with rustc 1.85 or later. The first build downloads the crates of `src/rust/Cargo.lock`
from crates.io: they are not vendored. On Windows, the build needs Rtools and Rust's `x86_64-pc-windows-gnu`
target, the only Windows target verified to link and install.

## From the development versions

Development builds before this release were numbered 0.1.0 until 9 December 2026: the earliest exported no
`compiled_sync()`, later ones had a `compiled_sync()` that took the nodes' ids, and the last took their number.
Then came 0.2.0 (commit 1b51c1f), with `compiled_sync(model, n_nodes, node_attributes, edgelist)`. This release
has that signature: it is newer than all of them, but numbered below 0.2.0.

- **A version requirement cannot tell them apart:** `ergmkit (>= 0.2.0)` refuses this release, and
  `(>= 0.1.0)` accepts the old builds. Check the export, then its signature, instead. The check tells the builds
  whose `compiled_sync()` takes the number of nodes (the last 0.1.0, 0.2.0 and this release) from the older ones;
  it does not identify the release:

  ```r
  "compiled_sync" %in% getNamespaceExports("ergmkit") &&
    "n_nodes" %in% names(formals(ergmkit::compiled_sync))
  ```
- **To replace an installed 0.2.0,** install the release over it,
  `remotes::install_github("EpiModel/ergmkit-R@v0.1.0", force = TRUE)`, or `renv::install()` it, then
  `renv::snapshot()`, in an renv project. `packageVersion("ergmkit")` then says 0.1.0.

Changes since the development build 0.2.0 at `6af520c`:

- **Draws.** The pinned reference draws are unchanged. Draws differ where a number used to reach the engine
  inexactly: a `per_node` at a rounding boundary (5.5 / 6 proposals per node on 6 nodes now makes 6 proposals, as
  the engine's rule says, not 5) or an `absdiff()` power that 15 significant digits wrote wrongly. Specs and
  controls now carry every number exactly, and a saved spec keeps its text wherever it was exact.
- **Categorical attributes** code values by one rule, before and after a spec is saved (`?spec_json`). A string
  or a factor's label matches the level with that label, compared in UTF-8 whatever its encoding. Against
  character levels, or any spec read back, a number takes the level R writes for it, else, for 0 and 1, the level
  `"FALSE"` or `"TRUE"`; a logical takes its own text, else its number's label. A level's own label always comes
  first. Numbers and logicals still match numeric or logical levels by value before saving.
  - **Now refused:** a string or factor label that is not a level's label, as `"01"` for the level `1` or `"1"`
    for `TRUE`, which matched before saving; a missing string or factor label, which matched a level `"NA"`.
  - **Now matched:** `1` to the character level `"TRUE"` when no level is `"1"`, and `TRUE` to the level `"1"`
    when none is `"TRUE"`, saved or not; the string `"TRUE"` to a logical level before saving; and, in a saved
    spec, 0 and 1 to a logical attribute's levels, and logicals to the levels 0 and 1.
- **Attribute names** select attributes by their text, whatever its encoding, in `compiled_sync()` as in the other
  calls. A sync looked names up by their bytes: two names of different texts with the same bytes, one in UTF-8 and
  one in Latin-1, could make it code the wrong attribute without an error, and a name in another encoding than the
  spec's could be missed (#69). Two names of one text are refused, as before.
  - **Now refused:** names, and the strings and factor labels of the attributes a model reads, that are marked
    `"bytes"` (their encoding unknown) or are not valid UTF-8. Declare their encoding, or convert them with
    `iconv()`.
- **Formulas and constraints:**
  - **now refused:** a list for a formula, a formula or constraint with a missing side or a sum with a missing
    operand, a call of `.`, and `blocks()` arguments that went unchecked when `levels` selected nothing;
  - **now checked:** a constraints formula's previously ignored left-hand side is evaluated and must give one
    nonmissing string. It does not select the sampler; `"TNT" ~ .` still works.
- **`simulate_exact(method = NULL)`** is refused: it ran tergm's chain.
- **`parse_spec()`** parses text only; `read_spec()` reads files.
- **`calibrate_proposals()`** tells apart the flows of a statistic name that their spec repeats, by position, as in
  `"formation: nodematch.g [statistic 2]"`.
- **Build:** the library Cargo has just built is the one linked, for rustc's host, or for `CARGO_BUILD_TARGET`: a
  target triple, or `host-tuple`; another form is refused before building. Windows builds for
  `x86_64-pc-windows-gnu`.
- **Help:**
  - what seeded draws guarantee: a model compiled again from a step's sorted edges is the same model, but may
    draw otherwise than the kept one;
  - what `from_ergm()` can see of a level selection changed since the fit;
  - which control settings a sampler leaves inactive;
  - the 2,048 combinations of levels that a draw by types takes;
  - runnable examples of the one-call simulations.

## Known limitations

- **Labels of numbers are the platform's:** on Windows, R writes large numbers in fixed notation with other last
  digits than on Linux and macOS (`1e23` under `scipen = 100`). A spec read back on another platform than the one
  that saved it can refuse such a number, or match it to the level of its other spelling, without an error.
  Scientific labels (`1e+23`) are the same everywhere; to name a category identically on every platform, give its
  value as its label's exact string.
- **A number that is not a level but writes a level's 15-digit label,** as `0.1 + 0.2` for the level `0.3`, is
  refused before saving and matches that level after (#65). A number with a class that R writes otherwise, such as
  a date, matches its level by number before saving and only as its text after.
- **`from_ergm()`** sees a level selection read from a variable changed since the fit only when the change alters
  a statistic's name or its count on the fit's network: a pooled `nodematch(levels = )` that now picks other
  levels with the same count goes unseen, as does a `blocks()` change that fixes as many dyads (#45).
- `R CMD check` warns that the library calls `abort`, which Rust's standard library brings.
- Windows on ARM is not verified.
- The package is not on CRAN.
