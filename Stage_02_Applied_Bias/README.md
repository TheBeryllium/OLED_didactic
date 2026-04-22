# Stage 02 — Applied Bias

This stage adds an external voltage to the equilibrium picture.

## Physics behind this stage

The device already has a built-in electrostatic drop from the contact alignment.
When an external voltage is applied, the relevant drop across the organic stack becomes:

\[
V_{net} = V_{bi,eff} - V_{app}
\]

This changes:
- the field magnitude
- the band tilt
- where carriers would likely accumulate
- where recombination would likely become more important

At this stage these effects are still represented **qualitatively**.

## What we are studying

We study:
- cancellation or reversal of the built-in field
- how bias changes slope and drop
- how likely activity zones move under forward bias

## Main functionalities

- single-layer and bilayer modes
- voltage sweeps
- thickness overrides
- custom material support
- field direction arrow
- field magnitude
- band tilt / energy slope
- total energy drop across the stack

## How to run it

### Single layer at one voltage
```bash
python simulator.py single TCTA --thickness 80 --voltage 2.5
```

### Bilayer at one voltage
```bash
python simulator.py bilayer HTL_EML --voltage 2.5
```

### Bilayer sweep
```bash
python simulator.py bilayer HTL_EML --sweep --v-start 0 --v-stop 4 --npts-v 5
```

### Bilayer with thickness overrides
```bash
python simulator.py bilayer HTL_EML --voltage 2.5 --t1 50 --t2 20
```

### Export without showing plots
```bash
python simulator.py bilayer HTL_EML --voltage 2.5 --export outputs --no-show
```

## Important CLI options

### `--voltage`
Applied voltage in volts.

### `--sweep`
Run a sweep instead of a single voltage point.

### `--v-start`, `--v-stop`, `--npts-v`
Define the voltage sweep range and number of points.

### `--t1`, `--t2`
Override bilayer thicknesses.

## How to read the results

### Top panel
Shows:
- `Evac`
- `HOMO`
- `LUMO`

The annotation box gives:
- `V_app`
- `V_bi,eff`
- `V_net`
- field magnitude(s)
- band tilt
- total energy drop

### Bottom panel
Shows:
- `hole_tendency`
- `electron_tendency`
- `total_accumulation_tendency`
- `exciton_tendency`

## Important caution

These are **not true carrier densities**.
They are **qualitative educational indicators** meant to show likely trends.

## What to learn here

You should use this stage to understand:
- when the built-in field is reduced or reversed
- how thickness changes the field at fixed voltage
- how likely accumulation and exciton regions move under bias
