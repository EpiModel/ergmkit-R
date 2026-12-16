# Working on ergmkit-R

ergmkit-R is the R binding of the Rust crate ergmkit. Its own code is `R/`, `src/rust/src/` (the extendr glue),
`tests/`, `man/` and the build files. The crate is a dependency from crates.io, developed in its own repository,
github.com/EpiModel/ergmkit (see "The crate's version" below).

The binding follows the crate's conventions. For the Rust glue, they are in
[the crate's AGENTS.md](https://github.com/EpiModel/ergmkit/blob/v0.1.0/AGENTS.md); this file states them for the
R side.

## Names

1. A name's length follows its scope. Short names only for loop indices, closure arguments and temporaries a
   few lines long.
2. No abbreviation a reader can't decode: `formation`, not `form`; `persistence`, not `pers`; `edgelist`, not
   `el`; `node_attributes`, not `attrs`. Arguments of exported functions always outlive a few lines.
3. A name says what it holds (the domain concept), not where it is stored or the shape of its contents
   (`info`, `values`, `data`, `mode`).
4. Never shadow base R functions (`t`, `c`, `df`, `all`, `names`, `split`, `call`, `missing`, `levels`,
   `attributes`, `stop`).
5. One name, one meaning; one concept, one name.
6. A function's name says what it returns; a predicate reads as a question (`is_given`).
7. Follow the engine's vocabulary: `formation`, `persistence`, `sampler`, `candidate`, `attribute`,
   `n_nodes`, `n_steps`, `n_proposals`.

## Comments and docs

8. A comment says *why*, in one line, two at most. Longer explanations go to roxygen or a page under
   `docs/`. Comments never narrate history.
9. A comment states the truth about what it describes, and changes with the code.
10. Internal functions get `#'` docs with `@noRd`.
11. A parameter shared by several functions is documented once, on the highest-level function
    (`simulate_stergm()`, `compiled_step()`, `ergm_spec()`, `spec_json()`), and inherited elsewhere with
    `@inheritParams`.
12. An abbreviation is spelled out at first use; the package doc (`?ergmkit`) spells out those of the domain.
13. The help pages document the R interface: arguments, return values, R behaviour and errors, with a sentence on
    what a function does. The engine's method (its algorithms, statistics and choices) is described once, in the
    crate's wiki, and linked by URL pinned to the tag of the crate's version; neither the help pages nor the README
    repeat it.

## Design

14. Configuration is data. The binding builds what the crate takes (specs, controls, calibration settings, as
    JSON in the crate's formats) and re-implements none of its semantics or checks. The R side checks only
    what R alone can see: an argument's shape before it becomes JSON, and conflicts between R arguments.
15. One public way in: remove what a simpler path already covers, and keep one copy of each piece of logic.
16. Simple, strict behaviour over guessing and special-casing: no sentinel values, nothing dropped silently.
17. Arguments that set the cost of a run get no silent default.
18. Every input error, the R side's and the engine's, is an `ergmkit_error` condition:
    `stop(ergmkit_error(...))` in R, a returned condition from Rust (`engine_value()` raises it).

## Files, style, checks

19. Files are named for their topic, and no file mixes topics.
20. R follows the tidyverse style: `styler::style_file()` and `lintr::lint()` (`.lintr`: 80 columns) on each
    changed file. Rust keeps rustfmt's defaults and passes `cargo clippy -- -D warnings`; every
    `#[allow(...)]` gives its `reason`.
21. A change that should not change the draws shows it: `tests/testthat/test-reference.R` pins reference
    draws of every entry point, and a rename or a new crate version passes it unchanged. A change that alters a
    draw on purpose records the new values and says why.

## Layout

| | |
|---|---|
| `R/` | specs (`spec.R`) from formulas (`formula.R`); controls (`control.R`); compiled models (`compiled.R`), their calibration (`calibration.R`) and one-call simulations (`simulate.R`); the calls to Rust (`engine.R`); the package doc and the links to the crate's docs (`ergmkit-package.R`) |
| `inst/extdata/` | `spec-example.json`, a copy of the crate's reference example of the model spec (its `examples/spec-example.json`) |
| `src/rust/src/` | the glue (extendr): attributes coded (`levels.rs`), the other inputs (`input.rs`), specs (`spec.rs`), compiled models (`compiled.rs`) |
| `src/rust/Cargo.toml`, `Cargo.lock` | the glue's dependencies, the ergmkit crate among them, built at the versions of the lockfile (`--locked`) |
| `tests/testthat/` | against ergm: names and change statistics of every term; draws, steps, inputs; pinned reference draws |
| `docs/` | setting up an EpiModelHIV-p project, and its benchmark |

## The crate's version

The crate is changed, released and published to crates.io from its own repository; the package builds on a
released version. To move to a new one:

1. set it in `src/rust/Cargo.toml` and run `cargo update -p ergmkit` in `src/rust/`, so that `Cargo.lock` holds it;
2. set `ergmkit_tag` in `R/ergmkit-package.R` to its tag, regenerate `man/`, and update the same tag in the links
   of `README.md`, `docs/` and this file, and the version in the README's link to docs.rs;
3. copy the crate's `examples/spec-example.json` to `inst/extdata/` if it changed (`test-example.R` checks it);
4. the pinned reference draws must still pass (rule 21).

To work against crate changes not yet released, point the dependency at them in `src/rust/Cargo.toml` for the
time of the work, with a `[patch.crates-io]` section or a `git` dependency on the crate's branch, and update
`Cargo.lock`:

```toml
[patch.crates-io]
ergmkit = { path = "../../../ergmkit" }    # a clone of the crate, on its branch
```

Such a change never reaches `main`: the crate's release comes first, then the move to its version.

## Checks

The checks before a pull request, one build at a time (`CARGO_BUILD_JOBS` is 1 by default):

```sh
cd src/rust && cargo fmt --check && cargo clippy -j1 -- -D warnings && cd ../..
Rscript -e 'roxygen2::roxygenise()'              # commit man/ and NAMESPACE
R CMD INSTALL .                                   # no warnings
NOT_CRAN=true Rscript -e 'testthat::test_file("tests/testthat/test-simulate.R", package = "ergmkit", load_package = "installed")'
```

Run each test file that way, and the README's example when the API changes. `lintr::lint()` sees the package's
internal functions only when the new build is installed in the library path.
