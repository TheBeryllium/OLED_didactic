# Stage 03 — Injection and Mobility

This stage turns the bias picture into a reduced transport-aware model.

## Physics behind this stage

Up to Stage 02, the model says where activity is likely, but it does not distinguish whether holes or electrons are more limited.

Stage 03 introduces a **phenomenological transport-aware bridge**:
- injection is penalized by barriers
- barriers are reduced under forward bias
- transport depends on effective mobility
- interfaces can penalize one carrier side more than the other

This is still **not** a full self-consistent transport solver.
It is a reduced model designed to build intuition for bottlenecks.

## What we are studying

We study:
- hole-side vs electron-side limitation
- barrier-limited vs mobility-limited behavior
- charge balance
- likely shift of recombination tendency

## Main functionalities

- single-layer and bilayer modes
- voltage sweeps
- injection parameter control
- custom thickness support
- diagnostic bar plot
- accumulation / exciton tendency plot

## How to run it

### Bilayer at one voltage
```bash
python simulator.py bilayer HTL_EML --voltage 2.5
```

### Single layer
```bash
python simulator.py single TCTA --voltage 2.5
```

### Sweep
```bash
python simulator.py bilayer HTL_EML --sweep --v-start 0 --v-stop 4 --npts-v 5
```

### Tune model parameters
```bash
python simulator.py bilayer HTL_EML --voltage 2.5 --beta-h 0.35 --beta-e 0.15 --kT-eff 0.10
```

## Functionalities

- single-layer and bilayer modes
- voltage sweeps
- injection parameter control
- custom thickness support
- diagnostic bar plot
- accumulation / exciton tendency plot

## Important CLI options

### `--J0-h`, `--J0-e`
Injection prefactors.

### `--beta-h`, `--beta-e`
Bias-driven barrier lowering for holes and electrons.

### `--gamma-h`, `--gamma-e`
Interface transmission softness.

### `--kT-eff`
Effective thermal smoothing parameter.

## How to read the bar plot

### `Jh_inj`
Hole injection indicator.  
Large value → easier hole injection.

### `Je_inj`
Electron injection indicator.  
Large value → easier electron injection.

### `Throughput_h`
Hole transport capability through the device.  
It combines injection and effective mobility.

### `Throughput_e`
Electron transport capability through the device.  
It combines injection and effective mobility.

### `Current proxy`
Reduced current-like bottleneck indicator.  
Useful for trends, but **not** a real current density.

### `Charge balance`
Relative balance between hole and electron transport.  
Values near 1 mean balanced behavior; much smaller values indicate strong imbalance.

## Extra plot information

The top plot now also shows:
- `V_bi,eff`
- hole barrier
- electron barrier

These help connect the plotted reduced-model quantities to their physical origin.

## How to read the lower plot

It shows:
- hole presence tendency
- electron presence tendency
- accumulation tendency
- exciton tendency

These are still **qualitative indicators**, not self-consistent densities.

## What to learn here

This stage is about:
- identifying the limiting carrier side
- separating injection limitation from mobility limitation
- understanding why a nice energy diagram alone does not guarantee balanced operation
