# OLED Physics Educational Toolkit — Freeze Checkpoint (V1 to V4.1)

This bundle is the **reference checkpoint** before moving on to Stage 05 and beyond.

The intention is clear:
- **do not modify V1–V4.1 further**
- use this bundle as the stable didactic baseline
- develop only **V5 onward** in future work

## What is included

### Stage 01 — Equilibrium
Focus:
- work-function mismatch
- built-in voltage
- equilibrium field
- band tilt

### Stage 02 — Applied Bias
Focus:
- bias vs built-in field
- net field under forward bias
- flat-band-like behavior
- qualitative accumulation / exciton tendencies

### Stage 03 — Injection and Mobility
Focus:
- phenomenological injection
- barrier lowering
- mobility asymmetry
- current proxy
- charge balance

### Stage 04 — First 1D Transport Solver
Focus:
- self-consistent potential
- electric field
- electron and hole densities
- simple recombination
- current continuity diagnostics

### Stage 04.1 — Transport Platform Upgrade
Focus:
- `basic` vs `sg` transport-platform workflow
- direct comparison mode
- sweep workflow
- current-error diagnostics
- solver / discretization awareness

## Philosophy of the toolkit

This is an **educational physics ladder**.

You are not meant to jump directly to the most advanced stage without understanding the earlier ones.

The correct learning sequence is:

1. **Alignment**
2. **Bias**
3. **Injection / asymmetry**
4. **Self-consistent transport**
5. **Numerical comparison platform**

That progression is deliberate.

## Folder structure

- `Stage_01_Equilibrium/`
- `Stage_02_Applied_Bias/`
- `Stage_03_Injection_and_Mobility/`
- `Stage_04_Transport/`
- `Stage_04_1_Transport_Platform/`
- `common/`
- `PARAMETER_HANDBOOK.md`
- `TUTORIAL_HANDBOOK.md`
- `FUTURE_DEVELOPMENT_ROADMAP.md`

## General command style

### Single-layer mode
```bash
python Stage_X/simulator.py single <MATERIAL> [options]
```

### Bilayer mode
```bash
python Stage_X/simulator.py bilayer <SCENARIO> [options]
```

### Useful helper commands
```bash
python Stage_X/simulator.py --list-materials
python Stage_X/simulator.py --list-scenarios
```

### Export without opening a plot window
```bash
python Stage_X/simulator.py bilayer HTL_EML --export outputs --no-show
```

## Shared educational message across stages

Each stage answers a different question:

- **Stage 01:** how do levels align?
- **Stage 02:** what changes under applied voltage?
- **Stage 03:** which carrier side is limiting?
- **Stage 04:** how do charge, field, and current emerge together?
- **Stage 04.1:** how much do numerical transport choices affect interpretation?

## How to use this checkpoint

The best way to use this bundle is **vertically**, not randomly.

Choose one scenario, such as:
- `HTL_EML`
- or `EML_ETL`

Then run it through all stages:
1. Stage 01
2. Stage 02
3. Stage 03
4. Stage 04
5. Stage 04.1

That lets you watch the same device become progressively richer physically.

## How to read exported files

### `*_summary.json`
Contains scalar results:
- voltages
- barriers
- field values
- current or current proxy
- likely accumulation / exciton positions

### `*_profiles.csv`
Contains position-dependent results:
- energy levels
- field
- densities or tendencies
- recombination-like quantities where applicable

### Figures
Saved as:
- `.png`
- `.pdf`
- `.svg`

Use:
- `png` for quick inspection
- `pdf` / `svg` for high-quality reuse

## Important note

This checkpoint is **didactic**, not research-grade.
That is intentional.

- Stage 01–02 are mainly electrostatic
- Stage 03 is phenomenological
- Stage 04 is the first self-consistent solver
- Stage 04.1 is a transport-platform / workflow comparison layer

It is supposed to be:
- understandable
- testable
- extendable
- honest about its limitations
