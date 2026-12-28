# ergmkit (R)

[![Digital Object Identifier: 10.5281/zenodo.25387915](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25387915-blue)](https://doi.org/10.5281/zenodo.25387915)

R package for the Rust crate [ergmkit](https://github.com/EpiModel/ergmkit), its statnet side: tergm's STERGM time step and exact
draws from dyad-independent ERGMs, from ergm formulas and fits, with the engine's speed.

- **Formulas and fits become model specs** (`ergm_spec()`, `from_ergm()`): the language-agnostic description the
  engine builds its models from, as JSON (`spec_json()`, `read_spec()`, `parse_spec()`). A fit's coefficients map
  onto a spec by name (`spec_coefs()`).
- **Simulation on edgelists:** a model compiled once (`compile_stergm()`), brought to the population and network
  of each step (`compiled_sync()`) and stepped (`compiled_step()`); or in one call (`simulate_stergm()`,
  `simulate_exact()`).
- **How many proposals a step needs** (`calibrate_proposals()`), measured once per model, for
  `stergm_control(per_node = )`.

## Install

Building from source requires R >= 4.4, Cargo >= 1.85 and rustc >= 1.85.
Installation checks each tool on `PATH`, then in `$CARGO_HOME/bin`, `~/.cargo/bin`
and, on Windows, `%USERPROFILE%/.cargo/bin`. To select either executable explicitly,
set `CARGO` or `RUSTC` to its absolute path. An invalid override stops installation.
Install or update Rust with your system package manager or [rustup](https://rustup.rs/).

At the first build from GitHub, Cargo fetches the crate
[ergmkit](https://crates.io/crates/ergmkit) from crates.io with the other dependencies (extendr-api, serde_json,
rand_xoshiro and theirs), at the versions of `src/rust/Cargo.lock`.

```r
# a release, by its tag: 0.1.0
remotes::install_github("EpiModel/ergmkit-R@v0.1.0")
# or the latest commit on main:
# remotes::install_github("EpiModel/ergmkit-R")
```

or, from a clone, `R CMD INSTALL .` (or `R CMD build .` then install the tarball). `CARGO_BUILD_JOBS` sets
cargo's jobs (1 by default). The library is built for rustc's host, or for `CARGO_BUILD_TARGET` if set: a target
triple, or `host-tuple` for the host. Another form, such as a custom target's JSON file, is refused before building,
and a `build.target` in cargo's configuration files is not used. Set `CARGO_BUILD_TARGET` when R runs on another
target than rustc's host. On Windows, the library is built for `x86_64-pc-windows-gnu`, Rtools' target, unless
`CARGO_BUILD_TARGET` is set, and the build needs Rtools and that Rust target
(`rustup target add x86_64-pc-windows-gnu`). The Windows recipe accepts triples ending in `-windows-gnu` or
`-windows-gnullvm`, or `host-tuple` on such a host. The target must match R and its toolchain. Only
`x86_64-pc-windows-gnu` has been verified to link and install.

**On Windows with Rust 1.101 or later,** building also needs GNU `ld` 2.44 or later. Rtools 45 has 2.43.1, with
which the package would install, then crash R, so installation stops. Install Rust 1.100.1 beside your version:

```sh
rustup toolchain install 1.100.1 --profile minimal --target x86_64-pc-windows-gnu
```

then select it in R for the installation. Running models does not need it.

```r
Sys.setenv(RUSTUP_TOOLCHAIN = "1.100.1")
remotes::install_github("EpiModel/ergmkit-R")
Sys.unsetenv("RUSTUP_TOOLCHAIN")
```

### Build a release for the Comprehensive R Archive Network (CRAN)

From the repository root on Linux or macOS, run `./tools/build-cran.sh` with
Git, Cargo, R and `tar` with `xz` support. The script packages the **last
commit** (`HEAD`), ignoring local edits. It writes `ergmkit_<version>.tar.gz`
in the repository root, replacing any archive of the same name.

The script checks the crate names and versions against `inst/COPYRIGHTS`.
When they change, review the authors and license notices there and in
`DESCRIPTION` before committing. The archive includes the locked Rust sources
in `src/rust/vendor.tar.xz`. Installation extracts them with `tar -xJf` and
builds with `cargo build --frozen`, so no crate downloads are needed.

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

## Documentation

- **The R interface:** the help pages, from `?ergmkit`. `?ergm_spec` says which terms, attributes and constraints
  are supported; `?stergm_control` which arguments pick which sampler.
- **The engine's method**, in ergmkit's wiki at the version this package builds on:
  [Choosing a sampler](https://github.com/EpiModel/ergmkit/blob/v0.1.1/docs/wiki/13-Choosing-a-sampler.md)
  (which sampler for which model, and why),
  [Stopping rules](https://github.com/EpiModel/ergmkit/blob/v0.1.1/docs/wiki/12-Stopping-rules.md)
  (how many proposals, and how the calibration measures them),
  [Exact draws](https://github.com/EpiModel/ergmkit/blob/v0.1.1/docs/wiki/06-Exact-draws.md),
  and the [wiki's home](https://github.com/EpiModel/ergmkit/blob/v0.1.1/docs/wiki/Home.md)
  for the rest. The format of the JSON model spec is in
  [ergmkit's README](https://github.com/EpiModel/ergmkit/blob/v0.1.1/README.md#the-model-spec-json).
- **EpiModel:** the modules that step EpiModel's networks with this package are in EpiModelHIV-p (branch
  `4.0.x-ergmkit`, `R/mod.ergmkit.R`), a separate repository whose access is restricted, which this package does
  not need. [docs/epimodelhiv-project.md](docs/epimodelhiv-project.md) says how to set
  up an EpiModelHIV-p project with them; [docs/benchmark-epimodelhiv.md](docs/benchmark-epimodelhiv.md) compares
  their run time with tergm's.
- **Working on the package:** [AGENTS.md](AGENTS.md) gives its layout, how the crate's version is updated, its rules
  and its checks. The crate's API, which the glue in `src/rust/src/` calls, is on
  [docs.rs](https://docs.rs/ergmkit/0.1.1/ergmkit/).

## License

GPL-3 (version 3 only), as the Rust engine ergmkit: see [LICENSE](LICENSE).

## Citation

`citation("ergmkit")` gives separate references for the package and the Rust engine it builds on.
From version 0.1.1, the package reference includes the project's digital object identifier (DOI).
For version 0.1.0, use the release DOI below. GitHub's "Cite this repository" reads
[CITATION.cff](CITATION.cff).

- **The R package:** to cite it as a project, every version, use
  [10.5281/zenodo.25387915](https://doi.org/10.5281/zenodo.25387915). If you used **v0.1.0**, cite that release:
  [10.5281/zenodo.25387916](https://doi.org/10.5281/zenodo.25387916).
- **The Rust engine ergmkit,** cited apart: its version 0.1.1, which this package builds on, is
  [10.5281/zenodo.25717719](https://doi.org/10.5281/zenodo.25717719), and the engine as a project is
  [10.5281/zenodo.25245981](https://doi.org/10.5281/zenodo.25245981). See
  [ergmkit's citation](https://github.com/EpiModel/ergmkit#citing).
