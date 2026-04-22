# Stage 04.1 — Transport Platform Upgrade

This stage is a **transport-platform upgrade** on top of Stage 04.

## Physics / purpose behind this stage

The goal here is not to introduce a brand-new physical stage like doping.

The goal is to introduce a **solver comparison platform** so you can ask:

- does my interpretation depend on the numerical transport mode?
- do two different schemes agree?
- is the solution numerically robust?

So Stage 04.1 is a bridge between:
- physical interpretation
- numerical trustworthiness

## What we are studying

We study:
- `basic` vs `sg` transport-platform modes
- direct comparison workflow
- sweep behavior
- current-like diagnostics
- current-error diagnostics

## Important note

This is a **transport-platform comparison layer**, not yet the later full Stage 05+ physics expansion.

It is meant to be used after Stage 04, not instead of Stage 04.

## How to run it

### Single run — basic
```bash
python simulator_v41.py bilayer HTL_EML --voltage 2.5 --scheme basic
```

### Single run — sg
```bash
python simulator_v41.py bilayer HTL_EML --voltage 2.5 --scheme sg
```

### Sweep — one scheme
```bash
python simulator_v41.py bilayer HTL_EML --sweep --v-start 0 --v-stop 4 --npts-v 6 --scheme basic
```

### Direct comparison
```bash
python simulator_v41.py bilayer HTL_EML --sweep --v-start 0 --v-stop 4 --npts-v 6 --compare-schemes
```

## Functionalities

- `--scheme basic`
- `--scheme sg`
- `--compare-schemes`
- single-point runs
- sweep mode
- comparison plotting
- current-like diagnostic
- current-error diagnostic

## Important options

### `--scheme`
Choose:
- `basic`
- `sg`

### `--compare-schemes`
Runs both schemes on the same setup and overlays the results.

### `--voltage`
Single operating voltage.

### `--sweep`
Turns on voltage sweep mode.

### `--v-start`, `--v-stop`, `--npts-v`
Sweep range and number of points.

## How to read the outputs

### Single-point run
Printed:
- `J_mean`
- `J_std`
- `current_error = J_std / (|J_mean| + eps)`

Interpretation:
- small error → more internally consistent solution
- larger error → weaker numerical consistency

### Sweep plot
Shows current-like response vs voltage.

### Comparison mode
If `basic` and `sg` are close:
- the result is more numerically robust

If they differ strongly:
- the setup is more sensitive to discretization
- strong-field or stability effects may matter

## What to learn here

This stage teaches:
- solver awareness
- numerical robustness thinking
- why transport interpretation should not be completely blind to discretization choices
