# An EpiModelHIV project with ergmkit

How to run an EpiModelHIV-p project's networks with ergmkit: where the pieces are, how to install them, the two
controls that switch a simulation over, and the settings of the one-off network.

This covers tergmLite simulations only (`control_msm(tergmLite = TRUE)`, its default). Every network runs with
ergmkit. There is no fallback to tergm: a network or setting that ergmkit cannot run stops the simulation with an
error saying why, so you can fix it.

ergmkit takes over the network steps from step 1 on: EpiModel's `resim_nets` module, and step 1 at
initialization. Everything else stays EpiModel's:
- the estimation (`netest`) and its diagnostics (`netdx`);
- t0, which EpiModel draws with ergm from each fit;
- the edges correction (`edges_correct()`);
- the `dat.updates` hooks, the cumulative edgelist and the network statistics.

## The pieces

| Piece | Where | What it is |
|---|---|---|
| The R package ergmkit | this repository, github.com/EpiModel/ergmkit-R | Model specs from the fits' formulas, and compiled models stepped on edgelists. Its build fetches the Rust crate, so it is all you install |
| The EpiModel modules | EpiModelHIV-p, branch `4.0.x-ergmkit`, `R/mod.ergmkit.R` | `initialize_msm_ergmkit()`, `resim_nets_ergmkit()`, `simulate_dat_ergmkit()`, `ergmkit_specs()` and `calibrate_netest()` |
| Their tests | EpiModelHIV-p, `tests/testthat/test-ergmkit.R` | The specs of the fits, a simulation through the modules, and its restart |
| The Rust crate ergmkit | github.com/EpiModel/ergmkit, published on [crates.io](https://crates.io/crates/ergmkit) | The engine. Its [wiki](https://github.com/EpiModel/ergmkit/blob/v0.1.0/docs/wiki/Home.md) explains the method |

EpiModelHIV-p's repository is restricted: installing it (section 2) needs a `GITHUB_PAT` that can read it. The R
package ergmkit does not depend on it.

The modules are not in this package because this package stops at statnet: they know EpiModel's `dat` object.

## Requirements

- **Rust:** cargo and rustc 1.85 or later, wherever the package is built, the HPC included. Use conda-forge's
  `rust` in a pixi environment, or rustup in your home directory.
- **crates.io:** at the first build, cargo downloads ergmkit, extendr-api, serde_json, rand_xoshiro and their
  dependencies.
- **Versions tested:** EpiModel 2.7.0, EpiModelHIV-p `4.0.x-ergmkit`, ergm 4.12.0 and tergm 4.2.2.

## 1. Install the R package

Install the version that EpiModelHIV-p's branch requires (its `DESCRIPTION`): a release by its tag, or a commit of
the development version, pinned as for the other GitHub packages:

```r
remotes::install_github("EpiModel/ergmkit-R@v0.1.0")  # a release, by its tag
# or, instead, a commit of the development version:
# remotes::install_github("EpiModel/ergmkit-R@<sha>")
```

`CARGO_BUILD_JOBS` sets the number of cargo jobs (1 by default). With 1 job on a 2-core laptop, the install
takes about a minute and a half.

- **renv (the EpiModelHIV template):** run `renv::install("EpiModel/ergmkit-R@v0.1.0")` (or `@<sha>`), then
  `renv::snapshot()`. `renv::restore()` on the HPC builds the package from source, so cargo must be on the
  PATH there.

## 2. Install EpiModelHIV-p's ergmkit branch

The modules are part of EpiModelHIV-p, on its branch `4.0.x-ergmkit`:

```r
renv::install("EpiModel/EpiModelHIV-p@4.0.x-ergmkit")
renv::snapshot()
```

## 3. Estimate the networks as usual

Nothing changes in the estimation: the modules read the fits at the first step. It reads:
- the formation formula and `coef.form`, after the edges correction;
- the dissolution model and `coef.diss$coef.adj`;
- the constraints, and tergm's controls.

Every network must meet these requirements:

| | |
|---|---|
| terms | `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`, `nodecov`, `absdiff` (`pow`), `concurrent`, `degrange(from)` and `isolates`, in `offset()` or not |
| constraints | none, `blocks()` included |
| network | undirected, not bipartite |
| EpiModel | `tergmLite = TRUE`, without `tergmLite.track.duration`; proposals `discord + sparse` (tergm's default) |

Anything else stops the simulation at the network's first step (step 1 with `initialize_msm_ergmkit()`, step 2
otherwise) with an error such as:

```
Error: ergmkit: network 2: constraints are not supported: ~bd(maxout = 2)
```

The template's three networks (main, casual, one-off) meet them. When you change a formula, run a few steps
first: an unsupported term is an error the same way.

## 4. Switch the simulation over

```r
control <- control_msm(
  nsteps = ...,
  initialize.FUN = initialize_msm_ergmkit,
  resim_nets.FUN = resim_nets_ergmkit
)
```

- **`resim_nets_ergmkit()`** runs every step from step 2 on. It replaces EpiModel's
  `resim_nets()`:
  - The edges correction, the `dat.updates` hooks and the cumulative edgelist stay EpiModel's.
  - Each network's model is compiled at its first step and kept, in `dat$run$ergmkit_models`.
  - At each step, the model takes in the whole population (its nodes, their attributes and the network) and
    the new coefficients.
- **tergmLite** must stay on (`control_msm()`'s default). With `tergmLite = FALSE`, the first step is an error.
- **`initialize_msm_ergmkit()`** runs step 1 with ergmkit. t0 is the one EpiModel draws: with the same seed,
  t0 is identical to the t0 of `initialize_msm()`. Initialization is faster, 1.3 s
  against 2.2 s at 10k. Without this argument, step 1 is tergm's and ergmkit starts at step 2, which is also
  fine.
- **Restarts** (`control_msm(start = )` with a `netsim` object) go through `initialize_msm_ergmkit()` too: it
  calls `reinit_msm()`, and the models are compiled again at the first step after the restart, since a saved
  model cannot be restored. With the same model, attributes, coefficients, controls, edgelist in the same row
  order and step seed, recompiling gives the same step as syncing a kept model (`compiled_sync()`). This does
  not guarantee that a restart reproduces the uninterrupted run.

## 5. The sampler

`control_msm(ergmkit.control = )` sets the sampler of each network. It takes one list for every network, or an
unnamed list of lists, one per network in the fits' order (for the template: main, casual, one-off). A list
holds any of:

| setting | what it does | networks |
|---|---|---|
| `per_node` | proposals per node in place of tergm's rule | any |
| `separable = TRUE` | the separable step | with persistence (duration > 1) |
| `exact = "thinning"` (the default) or `"types"`; `FALSE` for tergm's chain | an exact draw from the formation model at every step, no MCMC | duration 1, dyad-independent formation |

`exact` with `per_node` is an error: an exact draw makes no proposals. `exact` on a network with persistence is
ignored. A dyad-dependent formation model (`concurrent`, `degrange`, `isolates`) cannot be drawn exactly: an
error at the first step.

**The default** (no `ergmkit.control`, or an empty list for a network):
- a duration-1 network is drawn exactly at every step, by thinning. Its formation model must be
  dyad-independent: otherwise the first step is an error, and `exact = FALSE` asks for tergm's chain instead.
  With `per_node` and no `exact`, it runs tergm's chain;
- a network with persistence runs tergm's chain and its adaptive number of proposals, with the project's
  `set.control.tergm`. Its steps match tergm's statistically, tergm's shortfalls at large sizes included.

### The one-off network

The template's one-off network has duration 1 and a dyad-independent formation model (`edges`, `nodematch`
and `nodefactor` on age.grp, race, risk.grp, deg.tot and role.class), so it is drawn exactly by default, by
thinning. Its attributes are categorical, so the draw by types is faster:

```r
control <- control_msm(
  ...,
  initialize.FUN = initialize_msm_ergmkit,
  resim_nets.FUN = resim_nets_ergmkit,
  ergmkit.control = list(list(), list(), list(exact = "types"))   # main, casual, one-off
)
```

- **Why exact.** Each step of a one-off network should be a fresh draw from its formation model. tergm's chain
  starts from last week's network and, with its stopping rule, keeps part of it: 4% of the edges at 1k, 12% at
  10k, 51% at 100k. The exact draw keeps only what chance gives (0.004%).
- **`"types"` or `"thinning"`.** Both give the same distribution. `"types"` needs categorical attributes, which
  the template's are, and is faster when they make few node types: 2.25 ms against 4.19 ms per step at 100k.
  Use `"thinning"` if you add a numeric attribute (`nodecov`, `absdiff`).
- **No proposals:** the draw makes none, so `per_node` does not apply.
- **Changing attributes:** the model is given each step's population, `deg.tot` included, as in the chain.
- **It changes the model.** Over 70 years in EpiModelHIV-p, against tergm's chain: one-off formations +18% at
  10k and +119% at 100k; HIV +1.2% and +6.8%; syphilis +69% and +548%. Calibrate the epidemic
  parameters with the exact draw on.

### Proposals per node (main and casual)

At large sizes, tergm's rule makes too few proposals. On the main network, it makes these proposals per node,
where the network's steps need 1:

| size | proposals per node |
|---|---|
| 10k | 1.13 |
| 100k | 0.28 |
| 1M | 0.08 |

At 100k, each step forms 8% fewer main partnerships than the model says.

**To set the number of proposals yourself,** measure it once per fit after estimation, then pass it in the
control:

```r
# tergm's chain; then the separable step, for networks with persistence
calibrate_netest(est$fit_main, replicates = 4000, reference = 16)
calibrate_netest(est$fit_main, separable = TRUE, replicates = 4000, reference = 16)
control <- control_msm(..., ergmkit.control = list(list(per_node = 2, separable = TRUE),
                                                   list(per_node = 0.5, separable = TRUE),
                                                   list(exact = "types")))   # main, casual, one-off
```

- **The cost:** `replicates` and `reference` have no default. A calibration makes about `replicates * reference`
  proposals per node; 4,000 and 16, as above, were the settings of the results below.
- **The template's fits:** the calibration recommended 2 per node for main, in both modes. For casual it
  recommended 1 in tergm's chain and 0.5 in the separable step.
- **Results change:** a change from tergm's rule changes the simulation, so calibrate the epidemic parameters
  with the setting you will use.
- **Further reading:** the crate's wiki pages [Choosing a sampler](https://github.com/EpiModel/ergmkit/blob/v0.1.0/docs/wiki/13-Choosing-a-sampler.md),
  [Exact draws](https://github.com/EpiModel/ergmkit/blob/v0.1.0/docs/wiki/06-Exact-draws.md) and [Stopping rules](https://github.com/EpiModel/ergmkit/blob/v0.1.0/docs/wiki/12-Stopping-rules.md).

## 6. Check that it ran

- **It ran at all:** a simulation that finishes ran every network with ergmkit; anything unsupported would have
  stopped it.
- **The configurations:** with `save.run = TRUE` (`control_msm()`'s default), each simulation keeps the
  configuration of each network in `sim$run[[s]]$ergmkit_configs[[network]]`. Its `control` is an
  `ergmkit::stergm_control()`, and printing it says the sampler in words. With the one-off settings above,
  `sim$run[[s]]$ergmkit_configs[[3]]$exact` is `"types"`.
- **The proposals:** `sim$run[[s]]$ergmkit_proposals` is the number of proposals in each network's last step
  (0 for an exact draw).
- **The networks:** with `save.nwstats = TRUE`, compare the network statistics with their targets, as for a
  tergm run.

## Updating

- **The package:** reinstall it at a new commit.
- **The modules:** reinstall EpiModelHIV-p's `4.0.x-ergmkit` branch.
- **New EpiModel versions:** the modules copy EpiModel 2.7.0's `resim_nets()` and `sim_nets_t1()`, so they must
  follow EpiModel's changes. EpiModel's main branch has the same `resim_nets()`. Its `sim_nets_t1()` adds one
  branch, for observed dynamic networks, which netest fits never take.
- **Later:** ergmkit issue #15 will move the population-size correction into the model. Until then, the modules pass
  `edges_correct()`'s coefficients at each step.

## Why t0 stays EpiModel's

ergmkit takes over at step 1. t0, the network a simulation starts from, stays EpiModel's draw.

**What EpiModel does at t0** (`sim_nets_t1()`):
- **The draw.** Each network is drawn by ergm from its formation model at the cross-sectional coefficients
  (`coef.form.crude`), starting from the fit's network: `simulate(formula, coef = coef.form.crude, basis = <fit's
  network>, dynamic = FALSE)`. EpiModelHIV-p uses a burn-in of 2e5 proposals.
- **The order.** The networks are drawn in turn, with a `dat.updates` hook between them. A network whose terms
  read the others' degrees (`nodefactor("deg.casl")` in the main network) sees the degrees of the networks
  already drawn.
- **Then step 1**, the first dynamic step.

**Skipping the draw is not an option.** The fits' own networks look like a natural start, but they fail when
networks read each other's degrees:
- each network is fitted on its own, with degree attributes assigned to match the targets. At t0 the hook
  replaces those attributes with the other fits' realized degrees, which are unrelated to them;
- at 10k nodes, the fits' networks are then far off target. Main ties on nodes with two casual partners are
  +49% (z +10); casual ties on nodes with a main partner are +34% (z +11).

**The alternative: t0 drawn by ergmkit.** The crate draws a network afresh with its current interface: a model
compiled with the cross-sectional coefficients and no persistence model, stepped once, exactly for the one-off
network and by a chain from the empty network for main and casual (the crate's wiki,
[Extending](https://github.com/EpiModel/ergmkit/blob/v0.1.0/docs/wiki/09-Extending.md#a-cross-sectional-draw),
has the check of these draws against ergm). Tried in place of EpiModel's t0:
- **Against EpiModel's t0:** drawing the three networks this way in EpiModel's order matched EpiModel's t0 for
  main and casual over 30 simulations (|z| < 1.8 on 39 statistics). The one-off is where they differed:
  - at t0's attributes, the one-off's equilibrium is 430–434 edges: the exact draw and an ergm chain of 2e6
    proposals agree;
  - EpiModel's 2e5 proposals from the fit's network reach only 400 edges.
- **The runtime cost:**

  | Nodes | Compile | Chain, 50 proposals per node, per network | Exact draw | ergm's t0 draw (2e5 proposals), per network |
  |---:|---:|---:|---:|---:|
  | 10k | 2 ms | 150–165 ms | 1 ms | 256–527 ms |
  | 100k | 12–15 ms | 2.2–2.5 s (measured at 10 per node, scaled) | 12 ms | |
  | 1M | | about 25–30 s (extrapolated) | | |

  A step costs about 3.3 ms per proposal per node at 10k: ergmkit makes ergm's 2e5 proposals in about 70 ms.
  - **In a 70-year run at 100k** (30–42 minutes), drawing the three networks costs about 5 s, under 0.3% of
    the run.
  - **Against EpiModel's fixed 2e5 proposals,** the work per node falls as the population grows. That draw
    keeps 2%, 42% and 88% of the start's main edges at 10k, 100k and 1M. A draw at a number of proposals per
    node scales with the population instead.

**What is chosen for now:** EpiModel keeps its own t0, and ergmkit steps the networks from step 1, each
network's model compiled on its t0 network.
