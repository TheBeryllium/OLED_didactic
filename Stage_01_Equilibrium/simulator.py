import argparse, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
sys.path.append(str(Path(__file__).resolve().parents[1]))
from common.materials import all_materials, list_materials, list_scenarios, SCENARIOS, validate_material, default_thickness
from common.io_utils import ensure_outdir, save_json, save_csv_dict_of_arrays

def v_bi(phi_anode, phi_cathode, dipoles):
    return (phi_anode - phi_cathode) - sum(dipoles)

def build_single(material, thickness_nm, phi_anode, phi_cathode):
    return {"mode":"single","layers":[material],"thickness_nm":[float(thickness_nm)],"phi_anode":phi_anode,"phi_cathode":phi_cathode,"dipoles":[0.0,0.0,0.0],"description":f"Single layer {material}"}

def build_bilayer(scenario, mats, phi_anode=None, phi_cathode=None, t1=None, t2=None):
    s = dict(SCENARIOS[scenario]); layer1=s["layer1"]; layer2=s["layer2"]
    t1_use = s["t1_nm"] if t1 is None else float(t1)
    t2_use = s["t2_nm"] if t2 is None else float(t2)
    if scenario == "custom1_custom2":
        t1_use = default_thickness(layer1, mats, t1_use) if t1 is None else float(t1)
        t2_use = default_thickness(layer2, mats, t2_use) if t2 is None else float(t2)
    return {"mode":"bilayer","layers":[layer1, layer2],"thickness_nm":[t1_use, t2_use],"phi_anode":s["phi_anode"] if phi_anode is None else phi_anode,"phi_cathode":s["phi_cathode"] if phi_cathode is None else phi_cathode,"dipoles":[s["dipole_a"], s["dipole_12"], s["dipole_c"]],"description":s["description"]}

def solve_equilibrium(stack, mats, npts=600):
    total_nm = sum(stack["thickness_nm"]); x_nm = np.linspace(0.0, total_nm, npts)
    boundaries = np.cumsum(stack["thickness_nm"]); layers = []
    for xi in x_nm:
        idx = int(np.searchsorted(boundaries, xi, side="right")); idx = min(idx, len(stack["layers"]) - 1); layers.append(stack["layers"][idx])
    HOMO0 = np.array([-mats[n]["HOMO"] for n in layers], dtype=float); LUMO0 = np.array([-mats[n]["LUMO"] for n in layers], dtype=float)
    Vbi = v_bi(stack["phi_anode"], stack["phi_cathode"], stack["dipoles"])
    if len(stack["layers"]) == 1:
        field = np.full_like(x_nm, Vbi / total_nm); layer_fields = [float(field[0])]
    else:
        t1, t2 = stack["thickness_nm"]; eps1 = mats[stack["layers"][0]]["eps_r"]; eps2 = mats[stack["layers"][1]]["eps_r"]
        denom = t1 / eps1 + t2 / eps2; F1 = Vbi / denom / eps1; F2 = Vbi / denom / eps2
        field = np.where(x_nm <= t1, F1, F2); layer_fields = [float(F1), float(F2)]
    phi = np.zeros_like(x_nm)
    for i in range(1, len(x_nm)): phi[i] = phi[i-1] + field[i-1] * (x_nm[i]-x_nm[i-1])
    total_drop = float(phi[-1] - phi[0])
    profiles = {"x_nm":x_nm, "phi_V":phi, "Evac_eV":-phi, "HOMO_eV":HOMO0-phi, "LUMO_eV":LUMO0-phi, "field_V_per_nm":field}
    summary = {"description":stack["description"],"mode":stack["mode"],"layers":stack["layers"],"thickness_nm":stack["thickness_nm"],"phi_anode_eV":stack["phi_anode"],"phi_cathode_eV":stack["phi_cathode"],"V_bi_eff_V":float(Vbi),"field_V_per_nm":layer_fields,"band_tilt_eV_per_nm":[abs(v) for v in layer_fields],"total_energy_drop_eV":abs(total_drop)}
    return summary, profiles

def add_field_box(ax, summary):
    txt = [f"V_bi,eff = {summary['V_bi_eff_V']:.2f} V"]
    if summary["mode"] == "single":
        txt += [f"t = {summary['thickness_nm'][0]:.1f} nm",f"|E| = {abs(summary['field_V_per_nm'][0]):.4f} V/nm",f"Band tilt = {abs(summary['band_tilt_eV_per_nm'][0]):.4f} eV/nm"]
    else:
        txt += [f"t1 = {summary['thickness_nm'][0]:.1f} nm, t2 = {summary['thickness_nm'][1]:.1f} nm",f"|E1| = {abs(summary['field_V_per_nm'][0]):.4f} V/nm",f"|E2| = {abs(summary['field_V_per_nm'][1]):.4f} V/nm",f"Tilt1 = {abs(summary['band_tilt_eV_per_nm'][0]):.4f} eV/nm",f"Tilt2 = {abs(summary['band_tilt_eV_per_nm'][1]):.4f} eV/nm"]
    txt.append(f"ΔE across stack = {summary['total_energy_drop_eV']:.2f} eV")
    ax.text(0.98,0.98,"\n".join(txt), transform=ax.transAxes, va="top", ha="right", bbox=dict(boxstyle="round", facecolor="white", alpha=0.85), fontsize=9)

def add_field_arrow(ax, profiles):
    x = profiles["x_nm"]; ymid = 0.5*(float(np.min(profiles["HOMO_eV"])) + float(np.max(profiles["LUMO_eV"])))
    direction = -1 if profiles["field_V_per_nm"][len(profiles["field_V_per_nm"])//2] > 0 else 1
    x0 = 0.25*max(x); x1 = x0 + direction*0.20*max(x)
    ax.annotate("", xy=(x1, ymid), xytext=(x0, ymid), arrowprops=dict(arrowstyle="->", lw=2))
    ax.text((x0+x1)/2, ymid+0.15, "Internal electric field", ha="center", fontsize=9)

def plot_single(summary, profiles, export_prefix=None, show=True):
    fig, ax = plt.subplots(figsize=(9,5.5))
    ax.plot(profiles["x_nm"], profiles["Evac_eV"], "--", linewidth=2, label="Evac")
    ax.plot(profiles["x_nm"], profiles["HOMO_eV"], linewidth=2.5, label="HOMO")
    ax.plot(profiles["x_nm"], profiles["LUMO_eV"], linewidth=2.5, label="LUMO")
    ax.set_xlabel("Position (nm)"); ax.set_ylabel("Energy (eV)")
    ax.set_title(f"Stage 01 equilibrium | {summary['description']}")
    ax.grid(True, alpha=0.3); ax.legend()
    add_field_arrow(ax, profiles); add_field_box(ax, summary)
    plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)

def main():
    p = argparse.ArgumentParser(description="Stage 01 — equilibrium electrostatics")
    p.add_argument("--custom-file", default="custom12.py"); p.add_argument("--export", default=None); p.add_argument("--no-show", action="store_true"); p.add_argument("--list-materials", action="store_true"); p.add_argument("--list-scenarios", action="store_true")
    sub = p.add_subparsers(dest="mode")
    ps = sub.add_parser("single"); ps.add_argument("material"); ps.add_argument("--phi-anode", type=float, default=5.1); ps.add_argument("--phi-cathode", type=float, default=3.0); ps.add_argument("--thickness", type=float, default=None); ps.add_argument("--npts", type=int, default=600)
    pb = sub.add_parser("bilayer"); pb.add_argument("scenario"); pb.add_argument("--phi-anode", type=float, default=None); pb.add_argument("--phi-cathode", type=float, default=None); pb.add_argument("--t1", type=float, default=None); pb.add_argument("--t2", type=float, default=None); pb.add_argument("--npts", type=int, default=600)
    args = p.parse_args(); mats = all_materials(args.custom_file)
    if args.list_materials: list_materials(mats); return
    if args.list_scenarios: list_scenarios(); return
    if args.mode is None: p.print_help(); return
    if args.mode == "single":
        validate_material(args.material, mats); thickness = default_thickness(args.material, mats, 80.0) if args.thickness is None else args.thickness
        stack = build_single(args.material, thickness, args.phi_anode, args.phi_cathode); tag = f"stage01_single_{args.material}"; npts = args.npts
    else:
        stack = build_bilayer(args.scenario, mats, args.phi_anode, args.phi_cathode, args.t1, args.t2); tag = f"stage01_bilayer_{args.scenario}"; npts = args.npts
    summary, profiles = solve_equilibrium(stack, mats, npts=npts); print(summary)
    export_prefix = None
    if args.export:
        out = ensure_outdir(args.export); export_prefix = str(out / tag); save_json(f"{export_prefix}_summary.json", summary); save_csv_dict_of_arrays(f"{export_prefix}_profiles.csv", profiles)
    plot_single(summary, profiles, export_prefix=f"{export_prefix}_figure" if export_prefix else None, show=not args.no_show)

if __name__ == "__main__":
    main()
