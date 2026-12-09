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
| The R package ergmkit | this repository, github.com/EpiModel/ergmkit-R | Model specs from the fits' formulas, and compiled models stepped on edgelists. It carries the Rust crate, so it is all you install |
| The EpiModel layer | epimodel-libergm, [`R/epimodel/ergmkit.R`](https://github.com/AdrienLeGuillou/epimodel-libergm/blob/main/R/epimodel/ergmkit.R): one file, sourced | The modules: `resim_nets_ergmkit()`, `initialize_msm_ergmkit()`, `initialize_net_ergmkit()`, and `calibrate_netest()` |
| The layer's tests | epimodel-libergm, `R/epimodel/test-ergmkit.R` | SI models through the layer: the errors, the controls (the exact one-off draw included), restarts, EpiModel's t0 kept |
| The Rust crate ergmkit | github.com/EpiModel/ergmkit; here in `src/rust/ergmkit` | The engine. Its [wiki](https://github.com/EpiModel/ergmkit/blob/8f14a84037504490116a97ed2dfcb6c1ffda3fda/docs/wiki/Home.md) explains the method |
| A project that uses them | EMTemplate_libergm (the EpiModelHIV template with pixi) | `pixi.toml` (task `install-ergmkit`) and `R/hpc_configs.R`: the install, locally and on the HPC |

The four repositories are private: you need a `GITHUB_PAT` that can read them.

The layer is not in this package because this package stops at statnet. The layer knows EpiModel's `dat` object
and is meant to move into EpiModel, with `initialize_msm_ergmkit()` going to EpiModelHIV-p.

## Requirements

- **Rust:** cargo and rustc 1.85 or later, wherever the package is built, the HPC included. Use conda-forge's
  `rust` in a pixi environment, or rustup in your home directory.
- **crates.io:** at the first build, cargo downloads extendr-api, serde_json, rand_xoshiro and the crate's own
  dependencies.
- **Versions tested:** EpiModel 2.7.0, EpiModelHIV-p 3.3.2, ergm 4.12.0 and tergm 4.2.2.

## 1. Install the R package

Pin a commit, as for the other GitHub packages:

```r
remotes::install_github("EpiModel/ergmkit-R@<sha>")
```

`CARGO_BUILD_JOBS` sets the number of cargo jobs (1 by default). With 1 job on a 2-core laptop, the install
takes about a minute and a half.

- **renv (the EpiModelHIV template):** run `renv::install("EpiModel/ergmkit-R@<sha>")`, then
  `renv::snapshot()`. `renv::restore()` on the HPC builds the package from source, so cargo must be on the
  PATH there.
- **pixi (EMTemplate_libergm's setup):**
  1. Add `rust = ">=1.85"` to the `[dependencies]` of `pixi.toml`.
  2. Add the row `ergmkit	EpiModel/ergmkit-R	<sha>` to `github-pkgs.tsv`.

  `pixi run install-r-pkgs` then installs the package, locally and in the HPC workflows' first step.

## 2. Add the EpiModel layer

Copy `R/epimodel/ergmkit.R` and `R/epimodel/test-ergmkit.R` from epimodel-libergm into the project, for example
into `R/ergmkit/`. Note the epimodel-libergm commit you copied them from.

Source the layer into an environment of its own, in every script that builds a control:

```r
ergmkit_layer <- new.env()
sys.source("R/ergmkit/ergmkit.R", envir = ergmkit_layer)
```

**Why not `source()`.** With `ncores > 1`, EpiModel 2.7.0 runs the simulations in separate R sessions
(`future`'s multisession). A module from the global environment reaches them without the functions it calls,
which fails with `could not find function "sim_nets_t1_ergmkit"`. A module from its own environment carries that
environment with it. A plain `source()` works only with `ncores = 1`.

The tests run from the project root: `testthat::test_file("R/ergmkit/test-ergmkit.R")`.

You can also source the layer from a clone of epimodel-libergm next to the project, as EMTemplate_libergm does.
That clone must then also exist on the HPC, at the commit you want.

## 3. Estimate the networks as usual

Nothing changes in the estimation: the layer reads the fits at the first step. It reads:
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
  initialize.FUN = ergmkit_layer$initialize_msm_ergmkit,
  resim_nets.FUN = ergmkit_layer$resim_nets_ergmkit
)
```

- **`resim_nets_ergmkit()`** runs every step from step 2 on. It replaces EpiModel's
  `resim_nets()`:
  - The edges correction, the `dat.updates` hooks and the cumulative edgelist stay EpiModel's.
  - Each network's model is compiled at its first step and kept, in `dat$run$ergmkit_compiled`.
  - At each step, the model takes in the whole population (its nodes, their attributes and the network) and
    the new coefficients.
- **tergmLite** must stay on (`control_msm()`'s default). With `tergmLite = FALSE`, the first step is an error.
- **`initialize_msm_ergmkit()`** runs step 1 with ergmkit. t0 is the one EpiModel draws: with the same seed,
  t0 is identical to the t0 of `initialize_msm()`. Initialization is faster, 1.3 s
  against 2.2 s at 10k. Without this argument, step 1 is tergm's and ergmkit starts at step 2, which is also
  fine.
- **Restarts** (`initialize.FUN = reinit_msm`) need no change. A saved model cannot be restored, so
  `resim_nets_ergmkit()` compiles the models again at the first step after the restart. Restart points made
  with tergm work with ergmkit.
- **Parallel runs** (`ncores > 1`) work when the layer is sourced into its own environment (section 2). They
  were checked with `initialize_net_ergmkit()` and `resim_nets_ergmkit()` on two workers.

**If your EpiModelHIV-p branch changes `initialize_msm()`:** `initialize_msm_ergmkit()` is a copy of
EpiModelHIV 3.3.2's `initialize_msm()` with `sim_nets_t1()` replaced by `sim_nets_t1_ergmkit()`. If your
branch's initializer differs, copy yours and make that same one-line change.

The v3.3.x branch (3.3.4), for example, sets the time unit with `set_time_unit()`. With ARTnet's epistats it
sets the same value.

## 5. The sampler

`control_msm(ergmkit.control = )` sets the sampler of each network. It takes one list for every network, or an
unnamed list of lists, one per network in the fits' order (for the template: main, casual, one-off). A list
holds any of:

| setting | what it does | networks |
|---|---|---|
| `per_node` | proposals per node in place of tergm's rule | any |
| `separable = TRUE` | the separable step | with persistence (duration > 1) |
| `exact = "thinning"` (the default) or `"types"`; `FALSE` for tergm's chain | an exact draw from the formation model at every step, no MCMC | duration 1, dyad-independent formation |

Any other name, a list of lists of the wrong length, or `exact` on a network with persistence or with
`per_node` or `separable` is an error. A dyad-dependent formation model (`concurrent`, `degrange`, `isolates`)
cannot be drawn exactly: also an error, at the first step.

**The default** (no `ergmkit.control`, or an empty list for a network):
- a duration-1 network is drawn exactly at every step, by thinning. Its formation model must be
  dyad-independent: otherwise the first step is an error, and `exact = FALSE` asks for tergm's chain instead;
- a network with persistence runs tergm's chain and its adaptive number of proposals, with the project's
  `set.control.tergm`. Its steps match tergm's statistically, tergm's shortfalls at large sizes included.

### The one-off network

The template's one-off network has duration 1 and a dyad-independent formation model (`edges`, `nodematch`
and `nodefactor` on age.grp, race, risk.grp, deg.tot and role.class), so it is drawn exactly by default, by
thinning. Its attributes are categorical, so the draw by types is faster:

```r
control <- control_msm(
  ...,
  initialize.FUN = ergmkit_layer$initialize_msm_ergmkit,
  resim_nets.FUN = ergmkit_layer$resim_nets_ergmkit,
  ergmkit.control = list(list(), list(), list(exact = "types"))   # main, casual, one-off
)
```

- **Why exact.** Each step of a one-off network should be a fresh draw from its formation model. tergm's chain
  starts from last week's network and, with its stopping rule, keeps part of it: 4% of the edges at 1k, 12% at
  10k, 51% at 100k. The exact draw keeps only what chance gives (0.004%).
- **`"types"` or `"thinning"`.** Both give the same distribution. `"types"` needs categorical attributes, which
  the template's are, and is faster when they make few node types: 2.25 ms against 4.19 ms per step at 100k.
  Use `"thinning"` if you add a numeric attribute (`nodecov`, `absdiff`).
- **No proposals:** the draw makes none, so `ergmkit_n_mh` is 0 for that network and `per_node` does not apply.
- **Changing attributes:** the model takes in `deg.tot`'s changes, arrivals and departures at each step, as in
  the chain.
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
ergmkit_layer$calibrate_netest(est$fit_main, replicates = 4000, reference = 16)
ergmkit_layer$calibrate_netest(est$fit_main, separable = TRUE, replicates = 4000, reference = 16)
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
- **Further reading:** the crate's wiki pages [Choosing a sampler](https://github.com/EpiModel/ergmkit/blob/8f14a84037504490116a97ed2dfcb6c1ffda3fda/docs/wiki/13-Choosing-a-sampler.md),
  [Exact draws](https://github.com/EpiModel/ergmkit/blob/8f14a84037504490116a97ed2dfcb6c1ffda3fda/docs/wiki/6-Exact-draws.md) and [Stopping rules](https://github.com/EpiModel/ergmkit/blob/8f14a84037504490116a97ed2dfcb6c1ffda3fda/docs/wiki/12-Stopping-rules.md).

## 6. Check that it ran

- **It ran at all:** a simulation that finishes ran every network with ergmkit; anything unsupported would have
  stopped it.
- **The configurations:** with `save.run = TRUE` (`control_msm()`'s default), each simulation keeps the
  configuration of each network in `sim$run[[s]]$ergmkit[[network]]`. Its `control` is an
  `ergmkit::stergm_control()`, by name (`per_node`, `separable`, `exact`...), and printing it says the sampler
  in words. With the one-off settings above, `sim$run[[s]]$ergmkit[[3]]$control$exact` is `"types"`.
- **The proposals:** `sim$run[[s]]$ergmkit_n_mh` is the number of proposals in each network's last step (0 for
  an exact draw).
- **The networks:** with `save.nwstats = TRUE`, compare the network statistics with their targets, as for a
  tergm run.

## Updating

- **The package:** reinstall it at a new commit.
- **The layer:** copy both files again, and redo your change to `initialize_msm_ergmkit()` if you made one.
- **New EpiModel versions:** the layer copies EpiModel 2.7.0's `resim_nets()` and `sim_nets_t1()`, so they must
  follow EpiModel's changes. EpiModel's main branch has the same `resim_nets()`. Its `sim_nets_t1()` adds one
  branch, for observed dynamic networks, which netest fits never take.
- **Later:** ergmkit issue #15 will move the population-size correction into the model. Until then, the layer passes
  `edges_correct()`'s coefficients at each step.

## Why t0 stays EpiModel's

EpiModelHIV-p's `dat.updates` gives each network, at t0, degree attributes from the other fits' networks. Each
fit's own network is then off target, so a simulation cannot simply start from it. EpiModel's t0 draws each
network again from its fit, under those attributes. The crate's wiki page
[Extending](https://github.com/EpiModel/ergmkit/blob/8f14a84037504490116a97ed2dfcb6c1ffda3fda/docs/wiki/9-Extending.md#a-starting-network-a-reset) describes:
- what EpiModel does at t0;
- the alternative, a reset drawn by ergmkit, and its cost.
