# Benchmark: ergmkit vs tergm in EpiModelHIV-p

Run time of a full EpiModelHIV-p simulation (`netsim()`), with its networks stepped by tergm or by ergmkit, at
10k and 100k nodes over 12, 15 and 25 years (weekly steps). Setup as in
[epimodelhiv-project.md](epimodelhiv-project.md): the EpiModelHIV-Template fits (main, casual, one-off).

These are historical measurements, recorded in November 2026 with a development build of this package (see
[How it was run](#how-it-was-run)), not with a release, and not run again since: they show the size of the gain,
not the timings of a release.

## Results

| Nodes | Engine  | Setting    | Total 12y | Total 15y | Total 25y | Mean / step | Speedup vs tergm | Speedup vs tergm `burnin_n` | Peak RAM |
|------:|---------|------------|----------:|----------:|----------:|------------:|-----------------:|----------------------------:|---------:|
|   10k | tergm   | default    |   5.3 min |   6.6 min |  10.9 min |      503 ms |            1.00x |                       1.04x |   390 MB |
|   10k | tergm   | `burnin_n` |   5.5 min |   6.9 min |  11.4 min |      524 ms |            0.96x |                       1.00x |   390 MB |
|   10k | ergmkit | calibrated |   2.6 min |   3.3 min |   5.4 min |      250 ms |            2.01x |                       2.10x |   383 MB |
|   10k | ergmkit | thinning   |   2.4 min |   3.0 min |   5.0 min |      229 ms |            2.19x |                       2.28x |   370 MB |
|   10k | ergmkit | default    |   2.5 min |   3.1 min |   5.1 min |      233 ms |            2.16x |                       2.25x |   372 MB |
|  100k | tergm   | default    |  20.8 min |  25.9 min |  42.9 min |     1978 ms |            1.00x |                       1.08x |   782 MB |
|  100k | tergm   | `burnin_n` |  22.6 min |  28.1 min |  46.4 min |     2140 ms |            0.92x |                       1.00x |   772 MB |
|  100k | ergmkit | calibrated |  15.5 min |  19.3 min |  32.0 min |     1472 ms |            1.34x |                       1.45x |   727 MB |
|  100k | ergmkit | thinning   |  15.4 min |  19.1 min |  31.6 min |     1454 ms |            1.36x |                       1.47x |   711 MB |
|  100k | ergmkit | default    |  14.9 min |  18.5 min |  30.6 min |     1408 ms |            1.40x |                       1.52x |   716 MB |

- **The fair comparison** is ergmkit `calibrated` against tergm `burnin_n`: both give each step about one proposal
  per node on the main network (see below). ergmkit is 2.1x faster at 10k and 1.45x at 100k.
- **Whole steps:** the times include EpiModelHIV-p's epidemic modules, which are the same in every run. The gain
  on the network steps alone is larger.
- **Run-to-run variation:** about 2% in the repeated tergm runs (four at each size). Each ergmkit setting ran
  once, so its variability is unknown. At 10k, `calibrated` took 9.2% longer than `thinning` (250 vs 229 ms);
  these settings differ only in the one-off draw. `default` took 1.7% longer than `thinning`. At 100k, `default`
  took 3.2% less time than `thinning` and 4.3% less than `calibrated`; the latter two differed by 1.2%.
- **Mean / step** excludes initialization (2 s at 10k, 7-8 s at 100k). It is stable over time: 12y and 25y agree
  within 1%.

## The settings

**tergm default:** EpiModelHIV-p's `control_msm()` default,
`set.control.tergm = control.simulate.formula.tergm(MCMC.burnin.min = 5000)` (tergm's own default is 1000), with
tergm's other defaults (`MCMC.burnin.max = 1e5`, `MCMC.burnin.pval = 0.5`).

**tergm `burnin_n`:** `MCMC.burnin.min` set to the number of nodes.

```r
control_msm(..., set.control.tergm = control.simulate.formula.tergm(MCMC.burnin.min = n_nodes))
```

- **Why.** tergm's number of proposals per step is set by an adaptive test whose window, threshold and cap
  are counted in proposals, independent of the network's size. So the proposals per node fall as the network
  grows. Below a model-dependent number of proposals per node, steps form too few edges.
  [statnet/tergm#139](https://github.com/statnet/tergm/issues/139) and
  [EpiModel/EpiModel#1136](https://github.com/EpiModel/EpiModel/issues/1136) show it. On EpiModelHIV-p's main
  network with `MCMC.burnin.min = 5000`, it is 1.12 proposals per node at 10k (formations -0.3%) and 0.28 at
  100k (-9.3%). One per node is right at every size.
- **The workaround** in those issues is `MCMC.burnin.min = MCMC.burnin.max = c * n`, with c = 1 for the main
  network. `burnin_n` sets only the minimum:
  - at 100k, `n` = 1e5 is also the default maximum, so every step makes exactly one proposal per node;
  - at 10k, it is at least one per node, and the adaptive test can add more, up to 1e5.
- **What it costs:** +4% at 10k and +8% at 100k, per whole step.
- **The one-off network** is not affected: EpiModelHIV-p's `control_msm(inst.resim = "exact")` (its default)
  draws it exactly in the tergm runs too. `burnin_n` applies to main and casual, like `per_node` in ergmkit.

**ergmkit:** `initialize.FUN = initialize_msm_ergmkit`, `resim_nets.FUN = resim_nets_ergmkit`, and
`ergmkit.control` set as follows (main, casual, one-off):

| setting | `ergmkit.control` |
|---|---|
| calibrated | `list(list(per_node = 1, separable = TRUE), list(per_node = 0.5, separable = TRUE), list(exact = "types"))` |
| thinning | as calibrated, with `exact = "thinning"` on the one-off network |
| default | `NULL`: tergm's chain and its adaptive number of proposals, and an exact draw by thinning for the one-off network |

`per_node` 1 and 0.5 are the inputs these runs were timed with, kept as they were. They are not the guide's
recommendation: its calibration of the template's fits gives 2 per node for main, in both modes, and 0.5 for
casual in the separable step ([epimodelhiv-project.md, section 5](epimodelhiv-project.md#5-the-sampler)).

## How it was run

- **Machine:** Intel Celeron 2955U (2 cores, 1.4 GHz), 1.8 GB RAM, Linux.
- **Software:** R 4.5.3 (pixi, conda-forge), EpiModel 2.7.0, EpiModelHIV-p `ergmkit` branch (2439bd0), tergm
  4.2.2, ergm 4.12.0, and this package at its development commit 7caff08 (2 November 2026), with the engine
  vendored in `src/rust/ergmkit`. Its `DESCRIPTION` said 0.1.0, but it is not the 0.1.0 release: its
  `compiled_sync()` took the nodes' ids, where the release takes their number.
- **Runs:** one simulation per row, 1 core, `set.seed(1)`, `verbose = FALSE`, one at a time in a fresh R
  process. The template's `R/netsim_settings.R` sets the parameters and initial conditions.
- **12 and 15 years:** read from the 25-year run. With the same seed, its first 624 and 780 steps are those of a
  12- and 15-year run.
- **Timing:** a user module that runs last in each step records the elapsed time:

```r
control_msm(..., timer.FUN = function(dat, at) {
  step_end[at] <<- proc.time()[["elapsed"]]
  dat
})
```

- **Total:** from the `netsim()` call to the end of the last step.
- **Mean / step:** `(step_end[n] - step_end[2]) / (n - 2)`.
- **Peak RAM:** the process's `VmHWM`.

## At 1M nodes

One EpiModelHIV-p simulation at 1M nodes, recorded in October 2026 (moved here from the crate's wiki, which
gave neither the machine nor the ergmkit settings):
- a week takes 5.5–6.1 s, and the network steps 11–18% of it; the rest is EpiModelHIV-p's epidemic modules;
- memory peaks at 3.9 GiB, of which ergmkit takes at most 0.2 GiB.
