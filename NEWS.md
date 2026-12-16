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

## Requirements

R 4.4 or later, and cargo with rustc 1.85 or later. The first build downloads the crates of `src/rust/Cargo.lock`
from crates.io: they are not vendored. On Windows, the build needs Rtools and Rust's `x86_64-pc-windows-gnu`
target.

## From the development versions

The package was developed in a private repository before this release. Its development builds were numbered 0.1.0
until 9 December 2026, the earlier ones with a `compiled_sync()` that took the nodes' ids, then 0.2.0 (commit
1b51c1f), with `compiled_sync(model, n_nodes, node_attributes, edgelist)`. This release has that signature: it is
newer than both, but numbered below 0.2.0.

- **A version requirement cannot tell them apart:** `ergmkit (>= 0.2.0)` refuses this release, and
  `(>= 0.1.0)` accepts the builds that took ids. Check the signature instead, as in
  `"n_nodes" %in% names(formals(ergmkit::compiled_sync))`.
- **To replace an installed 0.2.0,** install the release over it,
  `remotes::install_github("EpiModel/ergmkit-R@v0.1.0", force = TRUE)`, or `renv::install()` it, then
  `renv::snapshot()`, in an renv project. `packageVersion("ergmkit")` then says 0.1.0.

Changes since the development version 0.2.0:

- **Draws.** The pinned reference draws are unchanged. Draws differ where a number used to reach the engine
  inexactly: a `per_node` at a rounding boundary (5.5 / 6 proposals per node on 6 nodes now makes 6 proposals, as
  the engine's rule says, not 5) or an `absdiff()` power that 15 significant digits wrote wrongly. Specs and
  controls now carry every number exactly, and a saved spec keeps its text wherever it was exact.
- **Inputs now refused:**
  - `simulate_exact(method = NULL)`, which ran tergm's chain;
  - a missing string or factor label for a categorical attribute, which matched a level labelled `"NA"`;
  - a string or factor label that is not a level's label, as `"01"` for the level `1` or `"1"` for `TRUE`, which
    matched before a spec was saved;
  - malformed formulas and constraints: a list for a formula, a call of `.`, and `blocks()` arguments that went
    unchecked when `levels` selected nothing.
- **Inputs now accepted:** in a saved spec, 0 and 1 for a logical attribute's levels, and logicals for levels 0
  and 1, as before saving.
- **`parse_spec()`** parses text only; `read_spec()` reads files.
- **`calibrate_proposals()`** tells apart the flows of a statistic name that their spec repeats, by position, as in
  `"formation: nodematch.g [statistic 2]"`.
- **Build:** the library Cargo has just built is the one linked, for `CARGO_BUILD_TARGET` if set, else rustc's
  host. Windows builds for `x86_64-pc-windows-gnu`.
- **Help:**
  - what seeded draws guarantee: a model compiled again from a step's sorted edges is the same model, but may
    draw otherwise than the kept one;
  - what `from_ergm()` can see of a level selection changed since the fit;
  - which control settings a sampler leaves inactive;
  - the 2,048 combinations of levels that a draw by types takes;
  - runnable examples of the one-call simulations.

## Known limitations

- On Windows, a saved spec may not match a number beyond 2^53 whose level was written in fixed notation, as
  `1e23` under `scipen = 100` (#64).
- A numeric level and a distinct double with the same 15-digit label, as 0.3 and `0.1 + 0.2`, match after saving
  but not before (#65).
- `from_ergm()` cannot see a pooled `nodematch(levels = )` that reads a variable changed since the fit, if it now
  picks other levels with the same count (#45).
- `R CMD check` warns that the library calls `abort`, which Rust's standard library brings.
- The package is not on CRAN.
