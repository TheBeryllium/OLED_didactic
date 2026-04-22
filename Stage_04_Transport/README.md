# Stage 04 — First 1D Transport Solver

This stage solves a first self-consistent 1D transport problem.

## Physics behind this stage

This is the first stage where:
- field is no longer only imposed
- charge density is no longer guessed
- current is no longer only a proxy

The solver couples:
- electrostatic potential
- electron density
- hole density
- drift + diffusion current
- simple recombination

So this is the first stage where the device starts behaving like a **true transport problem**.

## What we are studying

We study:
- how charge accumulation modifies the field
- how electron and hole densities distribute spatially
- how carrier overlap defines an exciton / recombination zone
- how current emerges from the solved profiles

## How to run it

### Single layer
```bash
python simulator.py single TCTA --thickness 80 --voltage 2.5
```

### Bilayer
```bash
python simulator.py bilayer HTL_EML --voltage 2.5
```

### Sweep
```bash
python simulator.py bilayer HTL_EML --sweep --v-start 0 --v-stop 4 --npts-v 5
```

### Export
```bash
python simulator.py bilayer HTL_EML --voltage 2.5 --export outputs --no-show
```

## Functionalities

- single-layer and bilayer transport runs
- voltage sweeps
- profile export
- current summary export
- clarified potential/field plot

## Important CLI options

### `--temperature`
Temperature in K.

### `--Nc`, `--Nv`
Effective DOS-like prefactors.

### `--B`
Effective recombination coefficient.

### `--npts`
Number of spatial grid points.

### `--max-nfev`
Maximum nonlinear solver work.

## How to read the plots

### Top panel
Shows:
- `Evac`
- `HOMO`
- `LUMO`

This is the energy picture of the self-consistent solution.

### Middle panel
Shows:
- blue curve = `Potential φ(x) [V]`
- orange curve = `Electric field E(x) [V/m]`

The info box clarifies:
- which curve is which
- `V_app`
- `V_bi,eff`
- `V_net`
- current summary
- `E(x) = - dφ/dx`

### Bottom panel
Shows:
- `n(x)`
- `p(x)`
- normalized charge accumulation tendency
- exciton tendency

## How to interpret the results

### Potential
- smooth slope = overall electrostatic drop
- curvature = sign that charge is redistributing

### Field
- constant field = closer to simple electrostatics
- varying field = space-charge effects are present

### `n(x)` and `p(x)`
These are the electron and hole densities that solve the transport equations self-consistently.

### `Jtot_mean_A_per_m2`
This is the mean total current density from the solved profiles.

### `Jtot_std_A_per_m2`
This is a useful diagnostic for how spatially uniform the computed current is.

## What to learn here

Use this stage to understand:
- how charge accumulation bends the field
- how carrier overlap defines a recombination zone
- how transport changes the simple picture from Stages 01–03
