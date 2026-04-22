# Stage 01 — Equilibrium

This stage models energy-level alignment **before current flows**.

## Physics behind this stage

Two separate subsystems become electrically connected:
- the electrodes
- the organic layer or layers

At equilibrium, the system cannot keep arbitrary independent electrochemical potentials.
The alignment produces:
- a built-in voltage
- an internal electric field
- a tilt of `Evac`, HOMO, and LUMO

In this stage, that tilt is treated purely electrostatically.

## What we are studying

We study:
- work-function mismatch
- field direction
- field magnitude
- thickness dependence
- dielectric partitioning in bilayers

## Main functionalities

- single-layer simulation
- bilayer simulation
- custom material support through `custom12.py`
- bilayer thickness overrides through `--t1` and `--t2`
- field direction arrow on the plot
- field magnitude on the plot
- band tilt / energy slope on the plot
- total energy drop across the stack on the plot

## How to run it

### List materials
```bash
python simulator.py --list-materials
```

### List bilayer scenarios
```bash
python simulator.py --list-scenarios
```

### Single layer
```bash
python simulator.py single TCTA --thickness 80
```

### Bilayer
```bash
python simulator.py bilayer HTL_EML
```

### Bilayer with custom thicknesses
```bash
python simulator.py bilayer HTL_EML --t1 50 --t2 20
```

### Export results
```bash
python simulator.py bilayer HTL_EML --export outputs --no-show
```

## Important CLI options

### `--thickness`
Single-layer thickness in nm.

### `--t1`, `--t2`
Bilayer thickness overrides in nm.

### `--phi-anode`, `--phi-cathode`
Override electrode work functions.

### `--custom-file`
Use a custom material file instead of the default `custom12.py`.

## How to read the plot

The plot shows:
- `Evac`
- `HOMO`
- `LUMO`

It also annotates:
- field direction
- field magnitude
- band tilt / energy slope
- total energy drop across the stack

### Interpretation
- steeper tilt = stronger field
- thinner layer at same built-in voltage = stronger field
- bilayer field partition depends on both thickness and dielectric constant

## What to learn here

This stage is about **alignment**, not current.
You should use it to build intuition for:
- why bands tilt at equilibrium
- how work functions set the built-in voltage
- why thickness matters even before transport is introduced
