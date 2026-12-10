# Multirate Time Integration

Local Nozzle_scitech build (30/10/2026), not on open-hydra.

With an explicit scheme the whole domain advances at the step of its stiffest cell, usually a wall row of a RANS boundary
layer. The multirate integrator gives every cell a step close to its own limit. The cells are sorted into levels: over the
macro step `DT` a cell of level `l` takes `2^l` Heun steps of `DT / 2^l`.

The scheme is that of branch `multirate` of DIMA-THRUST/MOSE (88de097, `doc/archive/MULTIRATE_PLAN.md`):

- **Levels.** `lev = clamp(ceil(log2(s DT / dt_cell)), 0, L)`, where `dt_cell` is the cell's explicit limit from
  `Compute_dt` and `s` is the safety margin.
- **Level rules.**
  - Two face neighbours differ by at most one level.
  - Across a block connection the first two rows on each side share one level, so connection faces are never level
    interfaces.
- **Step cap.** `DT <= min over the cells of dt_cell 2^lev / s`. A cell the levels do not resolve shortens the macro
  step; it never makes the scheme unstable.
- **Recursion.**
  - The stage 1 of a level runs before the finer levels and its stage 2 after them.
  - The finer levels read the coarser cells next to them interpolated linearly in time.
- **Flux telescoping.** At the faces between two levels the coarse cell receives exactly the flux the fine cells took
  over its step: mass, momentum and energy are conserved.

This version keeps the scheme but none of the launch machinery of that branch:

- The stage kernels sweep boxes of the stage's level and update only its cells.
- The ghosts, boundary fluxes and sources are skipped on the blocks without cells of that level.

## Keys

In `[MOSE-scheme]` (GPU dialect) or `[MOSE-Numerics]` (MOSE_open dialect):

| key | default | meaning |
|---|---|---|
| `multirate` | `f` | `t` integrates with the levels, `census` builds and prints them while the step stays explicit |
| `mr-ratio` | 16 | requested macro step in units of the smallest cell step, a power of 2 |
| `mr-safety` | 2 | margin: a cell's sub-step is at most its own limit divided by this factor |
| `mr-wall-safety` | 0 | margin of the cells within `mr-wall-rows` of a viscous wall (0: `mr-safety`) |
| `mr-wall-rows` | 10 | rows of the wall margin |
| `mr-lmax` | -1 | finest level (-1: from `mr-ratio` and the margins) |
| `mr-repart` | 20 | the levels are rebuilt at least every `mr-repart` macro steps |
| `mr-repart-hcap` | 0.8 | ... or when the cap of the frozen levels falls below this share of the step they were built for |
| `mr-print` | 200 | interval, in macro steps, of the `[MR]` lines |

Supported:

- `time-scheme = RK2`, `integration-variables = cons`, time-accurate runs;
- frozen chemistry, any number of ranks.

The run stops with an error on:

- IRS, preconditioning, `omega-source-relax`, a rotating frame or soot;
- chimera faces, more than one multigrid level.

An iteration (`Iter =` in the log, `iter-threshold`) is one macro step.

## Reading the `[MR]` lines

```
 [MR] iter 1  dt_min 1.144E-10  R_req 16.0  L 5  H_cap/H_req 1.000  R_eff 16.00  C_p 1.5  C_p_raw 1.4  passes 1  rule rounds 2
 [MR]   cells per level %:  L0 82.2  L1 9.7  L2 5.2  L3 2.3  L4 0.6  L5 0.0
```

- **`R_eff`:** the macro step in units of `dt_min`.
- **`C_p`:** the mean number of sub-steps per cell, `sum 2^lev / N`. The ideal gain against the explicit scheme is
  `R_eff / C_p`.
- **`light` line:** a macro step that kept the levels of the last full partition.

## Gates

- `multirate = t` with `mr-ratio = 1`, `mr-lmax = 0`, `mr-safety = 1` must give the explicit result bit for bit.
- With levels, compare a multirate run against the explicit run from the same field over the same time.
