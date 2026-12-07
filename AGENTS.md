# Working on ergmkit-R

ergmkit-R is the R binding of the Rust crate ergmkit. Its own code is `R/`, `src/rust/src/` (the extendr glue),
`tests/`, `man/` and the build files. `src/rust/ergmkit/` is the crate, a git subtree of
github.com/EpiModel/ergmkit: never edit it by hand; pull it (`git subtree pull`, see the README) and fix the
glue in a separate commit.

The binding follows the crate's conventions. For the Rust glue, they are in
[src/rust/ergmkit/AGENTS.md](src/rust/ergmkit/AGENTS.md); this file states them for the R side.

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

## Design

13. Configuration is data. The binding builds what the crate takes (specs, controls, calibration settings, as
    JSON in the crate's formats) and re-implements none of its semantics or checks. The R side checks only
    what R alone can see: an argument's shape before it becomes JSON, and conflicts between R arguments.
14. One public way in: remove what a simpler path already covers, and keep one copy of each piece of logic.
15. Simple, strict behaviour over guessing and special-casing: no sentinel values, nothing dropped silently.
16. Arguments that set the cost of a run get no silent default.
17. Every input error, the R side's and the engine's, is an `ergmkit_error` condition:
    `stop(ergmkit_error(...))` in R, a returned condition from Rust (`engine_value()` raises it).

## Files, style, checks

18. Files are named for their topic, and no file mixes topics.
19. R follows the tidyverse style: `styler::style_file()` and `lintr::lint()` (`.lintr`: 80 columns) on each
    changed file. Rust keeps rustfmt's defaults and passes `cargo clippy -- -D warnings`; every
    `#[allow(...)]` gives its `reason`.
20. A change that should not change the draws shows it: `tests/testthat/test-reference.R` pins reference
    draws of every entry point, and a rename or a subtree pull passes it unchanged. A change that alters a
    draw on purpose records the new values and says why.

The checks before a pull request, one build at a time (`CARGO_BUILD_JOBS` is 1 by default):

```sh
cd src/rust && cargo fmt --check && cargo clippy -j1 -- -D warnings && cd ../..
Rscript -e 'roxygen2::roxygenise()'              # commit man/ and NAMESPACE
R CMD INSTALL .                                   # no warnings
NOT_CRAN=true Rscript -e 'testthat::test_file("tests/testthat/test-simulate.R", package = "ergmkit", load_package = "installed")'
```

Run each test file that way, and the README's examples when the API changes.
