# bateman

![Rust · Pharmacokinetics](https://img.shields.io/badge/Rust-Pharmacokinetics-26675f?style=flat-square)

Where a prodrug releases its payload affects how much reaches the circulation. In Bateman, a graph describes the route through the gut. Its compartments specify which species can enter and where conversion, absorption and elimination occur.

The second integration test compares the simplest two-stage model with the analytical Bateman function.

[Install](#install) · [Example](#example) · [Status](#status)

<img src="docs/readme/example.png" alt="In a dimensionless two-stage linear system the first compartment decays and the second peaks at time log 2." width="610">

Analytical example with unit initial mass and dimensionless rates 2 and 1. The second compartment reaches half the initial mass at $t=\log 2$. [Figure source](docs/readme/example.tex)

## Crates

- `bateman-core` · compartment graph, release kernels, dosing schedules, adaptive ODE solver, mass-balance diagnostics
- `bateman-pd` · exposure integrators (AUC, Cmax, Cavg, time above threshold) and response functions (Hill, Emax, linear), composed through `PdLink`

## Install

```toml
[dependencies]
bateman-core = "0.2"
bateman-pd = "0.2"
```

## Example

```rust
use bateman_core::prelude::*;
use bateman_pd::{Auc, Hill, PdLink};

let graph = presets::murine_gut()?;
let stomach = graph.compartment_id("stomach").unwrap();

let schedule = Schedule::single_gavage(
    DoseSpec::NmolAbsolute(1000.0),
    BodyWeightG(25.0),
    stomach,
    presets::even_prodrug_mix(&graph),
    TimeHr(24.0),
);

let trajectory = Solver::default().run(&graph, &schedule, &ModelParameters::new())?;
assert!(trajectory.diagnostics.relative_error < 1e-6);

let plasma = graph.compartment_id("plasma").unwrap();
let product = graph.species_id("free_product").unwrap();
let index = graph.index_of(plasma, product).unwrap();
let volume = graph.compartment("plasma").unwrap().volume;

let effect = PdLink::new(Auc, Hill { emax: 1.0, ec50: 20.0, n: 2.0 })
    .apply(&trajectory, index, volume);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Conventions

- Every rate is per hour and every time is in hours. The unit is fixed at the
  type level. Seconds and hours cannot be mixed.
- The state vector is in nanomoles. Concentrations are derived at output time by
  dividing by a compartment volume.
- Release is one for one in molar terms: one nanomole of prodrug becomes one
  nanomole of product.
- Nothing leaves the state vector. Faecal loss and systemic elimination both
  move material into terminal compartments. The mass-balance report therefore
  tests the integration. A solve whose relative error exceeds the tolerance
  fails and returns no trajectory.

## Fitting parameters

Every edge of a graph has a default value and a canonical name. A subset of
values can be varied without rebuilding the topology:

| Edge | Name |
|---|---|
| transit | `k:{from}->{to}:{species}` |
| absorption | `ka:{from}->{to}:{species}` |
| elimination | `ke:{compartment}:{species}` |
| release kernel | `kernel:{compartment}:{field}` |

`CompartmentGraph::parameter_names` lists every name a graph accepts. A name the
graph does not accept is rejected before the solve runs. A misspelt parameter
cannot silently leave the model on its defaults.

## Event time semantics

Starting with 0.2.0, a noninitial intervention is represented by consecutive
pre-event and post-event samples at the exact same time. Output times are
nondecreasing; the zero-time sample is post-event. The solver always propagates
the accepted terminal state of each continuous interval and includes the exact
horizon, even when it is not on the output grid. A horizon intervention changes
the final sample and mass diagnostics. Trapezoidal exposure integration therefore
does not smear instantaneous jumps over a finite interval.

These are numerical representation and software correctness guarantees on
controlled fixtures, not clinical validation of a parameterisation.

## Status

Implemented and tested: the compartment graph with its validation, the three
release kernels, dosing schedules, named parameter overrides, and the exposure
and response layer. The deterministic solver reports mass-balance diagnostics.
Correctness is checked against closed forms: single-compartment exponential
decay and the two-step Bateman cascade, both to 1e-6.

Not yet implemented: the stochastic transit-time solver, Bayesian parameter
inference, and the Python bindings.

The rate values in `presets` are illustrative defaults chosen to give a
well-conditioned test problem. They are fitted to no published dataset. Neither crate
contains a platform-specific parameterisation.

## Licence

Apache-2.0. See `LICENSE-APACHE` and `NOTICE`.
