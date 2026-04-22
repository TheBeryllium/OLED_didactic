# Tutorial Handbook

This file explains how to use the toolkit didactically.

## Recommended learning workflow

Do **not** jump randomly between stages.

Pick one device scenario, for example:
- `HTL_EML`

Then run:

1. **Stage 01**
2. **Stage 02**
3. **Stage 03**
4. **Stage 04**
5. **Stage 04.1**

That lets you learn the same device at increasing levels of physical richness.

---

## Stage 01 — Equilibrium

### What you are studying
You are studying how the contacts and the organic layer(s) align at equilibrium.

### Example
```bash
python Stage_01_Equilibrium/simulator.py bilayer HTL_EML
```

### What to look at
- built-in voltage
- field direction
- field magnitude
- band tilt
- total energy drop

### What to learn
- why bands tilt at equilibrium
- why thickness matters even before current flows

---

## Stage 02 — Applied Bias

### What you are studying
You are studying how an external voltage modifies the electrostatic picture.

### Example
```bash
python Stage_02_Applied_Bias/simulator.py bilayer HTL_EML --voltage 2.5
```

### What to look at
- `V_app`
- `V_bi,eff`
- `V_net`
- change in field magnitude
- movement of accumulation / exciton tendencies

### What to learn
- when the built-in field is weakened
- how forward bias shifts likely activity zones

### Important caution
These are still **qualitative tendencies**, not physical carrier densities.

---

## Stage 03 — Injection and Mobility

### What you are studying
You are studying whether the device is limited more by hole-side or electron-side behavior.

### Example
```bash
python Stage_03_Injection_and_Mobility/simulator.py bilayer HTL_EML --voltage 2.5 --beta-h 0.35 --beta-e 0.15 --kT-eff 0.10
```

### What to look at
- `Jh_inj`
- `Je_inj`
- `Throughput_h`
- `Throughput_e`
- `Current proxy`
- `Charge balance`

### What to learn
- which carrier side is bottlenecking
- why injection and mobility are not the same thing

---

## Stage 04 — First self-consistent transport

### What you are studying
You are studying how field, charge, and current emerge together.

### Example
```bash
python Stage_04_Transport/simulator.py bilayer HTL_EML --voltage 2.5
```

### What to look at
- `phi(x)`
- `E(x)`
- `n(x)`
- `p(x)`
- charge accumulation
- exciton tendency
- `Jtot_mean_A_per_m2`
- `Jtot_std_A_per_m2`

### What to learn
- how charge bends the field
- how current becomes a solved quantity
- how transport changes the simple earlier picture

---

## Stage 04.1 — Transport platform comparison

### What you are studying
You are studying whether the interpretation depends on the numerical transport mode.

### Examples
```bash
python Stage_04_1_Transport_Platform/simulator_v41.py bilayer HTL_EML --voltage 2.5 --scheme basic
python Stage_04_1_Transport_Platform/simulator_v41.py bilayer HTL_EML --voltage 2.5 --scheme sg
python Stage_04_1_Transport_Platform/simulator_v41.py bilayer HTL_EML --sweep --v-start 0 --v-stop 4 --npts-v 6 --compare-schemes
```

### What to look at
- current-like response
- current error
- difference between `basic` and `sg`

### What to learn
- when the result is numerically robust
- when discretization choice matters

## Final didactic message

Use the toolkit to answer one question at a time:

- alignment?
- bias?
- injection bottleneck?
- self-consistent transport?
- numerical trust?

That is the right way to learn from it.
