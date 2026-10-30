# An EpiModelHIV project with ergmkit

How to run an EpiModelHIV-p project's networks with ergmkit: where the pieces are, how to install them, and the two
controls that switch a simulation over.

ergmkit takes over the network steps from step 1 on: EpiModel's `resim_nets` module, and step 1 at
initialization. Everything else stays EpiModel's:
- the estimation (`netest`) and its diagnostics (`netdx`);
- t0, which EpiModel draws with ergm from each fit;
- the edges correction (`edges_correct()`);
- the `dat.updates` hooks, the cumulative edgelist and the network statistics.

A network that ergmkit cannot simulate as tergm would is left to tergm, with a message.

## The pieces

| Piece | Where | What it is |
|---|---|---|
| The R package ergmkit | this repository, github.com/AdrienLeGuillou/ergmkit-R | Model specs from the fits' formulas, and compiled models stepped on edgelists. It carries the Rust crate, so it is all you install |
| The EpiModel layer | epimodel-libergm, [`R/epimodel/ergmkit.R`](https://github.com/AdrienLeGuillou/epimodel-libergm/blob/main/R/epimodel/ergmkit.R): one file, sourced | The modules: `resim_nets_ergmkit()`, `initialize_msm_ergmkit()`, `initialize_net_ergmkit()`, and `calibrate_netest()` |
| The layer's tests | epimodel-libergm, `R/epimodel/test-ergmkit.R` | SI models through the layer: the fallback to tergm, the controls, restarts, EpiModel's t0 kept |
| The Rust crate ergmkit | github.com/AdrienLeGuillou/ergmkit; here in `src/rust/ergmkit` | The engine. Its wiki is in `src/rust/ergmkit/docs/wiki/` |
| A project that uses them | EMTemplate_libergm (the EpiModelHIV template with pixi) | `pixi.toml` (task `install-ergmkit`) and `R/hpc_configs.R`: the install, locally and on the HPC |

The four repositories are private: you need a `GITHUB_PAT` that can read them.

The layer is not in this package because this package stops at statnet. The layer knows EpiModel's `dat` object
and is meant to move into EpiModel, with `initialize_msm_ergmkit()` going to EpiModelHIV-p.

## Requirements

- **Rust:** cargo and rustc 1.85 or later, wherever the package is built, the HPC included. Use conda-forge's
  `rust` in a pixi environment, or rustup in your home directory.
- **crates.io:** at the first build, cargo downloads extendr and serde.
- **Versions tested:** EpiModel 2.7.0, EpiModelHIV-p 3.3.2, ergm 4.12.0 and tergm 4.2.2.

## 1. Install the R package

Pin a commit, as for the other GitHub packages:

```r
remotes::install_github("AdrienLeGuillou/ergmkit-R@<sha>")
```

`CARGO_BUILD_JOBS` sets the number of cargo jobs (1 by default). With 1 job on a 2-core laptop, the install
takes about a minute and a half.

- **renv (the EpiModelHIV template):** run `renv::install("AdrienLeGuillou/ergmkit-R@<sha>")`, then
  `renv::snapshot()`. `renv::restore()` on the HPC builds the package from source, so cargo must be on the
  PATH there.
- **pixi (EMTemplate_libergm's setup):**
  1. Add `rust = ">=1.85"` to the `[dependencies]` of `pixi.toml`.
  2. Add the row `ergmkit	AdrienLeGuillou/ergmkit-R	<sha>` to `github-pkgs.tsv`.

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

A network runs with ergmkit when:

| | |
|---|---|
| terms | `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`, `nodecov`, `absdiff` (`pow`), `concurrent`, `degrange(from)` and `isolates`, in `offset()` or not |
| constraints | none. Any constraint, `blocks()` included, sends the network to tergm |
| network | undirected, not bipartite |
| EpiModel | tergmLite, without `tergmLite.track.duration`; proposals `discord + sparse` (tergm's default) |

Any other network is simulated by tergm. At its first step you get the message
`ergmkit: network 2 is simulated by tergm (<why>)`.

The template's three networks (main, casual, one-off) all run with ergmkit. When you change a formula, look for
that message.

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
  - At each step, the model takes in the departures, arrivals, attribute changes and new coefficients.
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

## 5. The sampler (optional)

**The default** is tergm's chain and its adaptive number of proposals, with the project's `set.control.tergm`.
The steps match tergm's statistically, tergm's shortfalls at large sizes included.

**At large sizes,** tergm's rule makes too few proposals. On the main network, it makes these proposals per node,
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
ergmkit_layer$calibrate_netest(est$fit_main)                     # tergm's chain
ergmkit_layer$calibrate_netest(est$fit_main, separable = TRUE)   # the separable step, for networks with persistence
control <- control_msm(..., ergmkit.control = list(per_node = 2))        # every network
control <- control_msm(..., ergmkit.control = list(list(per_node = 2, separable = TRUE),
                                                   list(per_node = 1), list(per_node = 1)))  # per network, in est's order
```

- **The template's fits:** the calibration recommended 2 per node for main, in both modes. For casual it
  recommended 1 in tergm's chain and 0.5 in the separable step.
- **Results change:** a change from tergm's rule changes the simulation, so calibrate the epidemic parameters
  with the setting you will use.
- **The exact one-off draw is not offered here.** It is a model change, and it is still undecided.
- **Further reading:** the crate's wiki pages [Choosing a sampler](../src/rust/ergmkit/docs/wiki/13-Choosing-a-sampler.md)
  and [Stopping rules](../src/rust/ergmkit/docs/wiki/12-Stopping-rules.md).

## 6. Check that it ran

- **No fallback:** no `ergmkit: network ... is simulated by tergm` message at the start.
- **The configurations:** with `save.run = TRUE` (`control_msm()`'s default), each simulation keeps the
  configuration of each network in `sim$run[[s]]$ergmkit[[network]]`:
  - `ok` must be `TRUE`;
  - `control` shows `per_node` and `mode` (0 for tergm's chain, 1 for the separable step).
- **The proposals:** `sim$run[[s]]$ergmkit_n_mh` is the number of proposals in each network's last step.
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
[Extending](../src/rust/ergmkit/docs/wiki/9-Extending.md#a-starting-network-a-reset) describes:
- what EpiModel does at t0;
- the alternative, a reset drawn by ergmkit, and its cost.
