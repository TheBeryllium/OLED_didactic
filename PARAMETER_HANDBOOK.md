# Shared Parameter Handbook

This handbook defines the main quantities used across **Stages 01–04.1**.

## 1. Contact and alignment parameters

### `phi_anode`
Anode work function. Unit: eV.

### `phi_cathode`
Cathode work function. Unit: eV.

### `dipole_a`, `dipole_12`, `dipole_c`
Simplified vacuum-level steps or interface dipole placeholders. Unit: eV.

These are not yet a full interface-physics treatment. They are educational alignment parameters.

## 2. Voltage parameters

### `V_app`
Applied voltage. Unit: V.

### `V_bi_eff`
Effective built-in voltage:
\[
V_{bi,eff} = (\phi_{anode} - \phi_{cathode}) - dipole_a - dipole_{12} - dipole_c
\]

### `V_net`
Net electrostatic drop:
\[
V_{net} = V_{bi,eff} - V_{app}
\]

## 3. Layer parameters

### `HOMO`
Stored as a positive value below vacuum. Unit: eV.

### `LUMO`
Stored as a positive value below vacuum. Unit: eV.

### `eps_r`
Relative permittivity.

### `mu_h`
Hole mobility. In the material file, unit: cm²/Vs.

### `mu_e`
Electron mobility. In the material file, unit: cm²/Vs.

### `thickness_nm`
Chosen or default thickness in nm.

## 4. Stage 03 parameters

### `J0_h`, `J0_e`
Injection prefactors.

### `beta_h`, `beta_e`
Barrier-lowering factors.

### `gamma_h`, `gamma_e`
Interface transmission softness.

### `kT_eff`
Effective thermal smoothing parameter. Unit: eV.

## 5. Stage 03 diagnostic outputs

### `Jh_inj`
Hole injection indicator.

### `Je_inj`
Electron injection indicator.

### `Throughput_h`
Hole-side transport indicator.

### `Throughput_e`
Electron-side transport indicator.

### `Current_proxy`
Reduced current-like bottleneck indicator.

### `Charge_balance`
Relative balance between the two carrier sides.

## 6. Stage 04 solver parameters

### `temperature`
Temperature. Unit: K.

### `Nc`, `Nv`
Effective DOS-like prefactors. Unit: m⁻³.

### `B`
Effective recombination coefficient. Unit: m³/s.

### `npts`
Number of grid points.

### `max_nfev`
Maximum nonlinear solver work.

## 7. Stage 04 computed profiles

### `phi_V`
Electrostatic potential. Unit: V.

### `E_V_per_m`
Electric field. Unit: V/m.

### `n_m3`
Electron density. Unit: m⁻³.

### `p_m3`
Hole density. Unit: m⁻³.

### `rho_C_per_m3`
Charge density. Unit: C/m³.

### `R_m3s`
Recombination-like quantity. Unit: m⁻³ s⁻¹.

## 8. Stage 04.1 platform parameters

### `scheme`
Numerical mode selector:
- `basic`
- `sg`

### `compare-schemes`
Runs both schemes on the same setup.

### `current_error`
In V4.1 this is:
\[
\delta J = \frac{J_{std}}{|J_{mean}| + \varepsilon}
\]

It is a numerical consistency diagnostic.
