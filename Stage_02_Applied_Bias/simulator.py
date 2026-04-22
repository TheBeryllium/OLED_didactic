import argparse, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
sys.path.append(str(Path(__file__).resolve().parents[1]))
from common.materials import all_materials, list_materials, list_scenarios, SCENARIOS, validate_material, default_thickness
from common.io_utils import ensure_outdir, save_json, save_csv_dict_of_arrays, save_csv_rows

def v_bi(phi_anode, phi_cathode, dipoles): return (phi_anode - phi_cathode) - sum(dipoles)
def build_single(material, thickness_nm, phi_anode, phi_cathode, voltage): return {"mode":"single","layers":[material],"thickness_nm":[float(thickness_nm)],"phi_anode":phi_anode,"phi_cathode":phi_cathode,"dipoles":[0.0,0.0,0.0],"V_app":voltage,"description":f"Single layer {material}"}
def build_bilayer(scenario, mats, phi_anode=None, phi_cathode=None, voltage=0.0, t1=None, t2=None):
    s = dict(SCENARIOS[scenario]); layer1=s["layer1"]; layer2=s["layer2"]; t1_use = s["t1_nm"] if t1 is None else float(t1); t2_use = s["t2_nm"] if t2 is None else float(t2)
    if scenario == "custom1_custom2": t1_use = default_thickness(layer1, mats, t1_use) if t1 is None else float(t1); t2_use = default_thickness(layer2, mats, t2_use) if t2 is None else float(t2)
    return {"mode":"bilayer","layers":[layer1,layer2],"thickness_nm":[t1_use,t2_use],"phi_anode":s["phi_anode"] if phi_anode is None else phi_anode,"phi_cathode":s["phi_cathode"] if phi_cathode is None else phi_cathode,"dipoles":[s["dipole_a"],s["dipole_12"],s["dipole_c"]],"V_app":voltage,"description":s["description"]}
def logistic(x,c,w): return 1/(1+np.exp((x-c)/max(w,1e-9)))
def logistic_rise(x,c,w): return 1/(1+np.exp(-(x-c)/max(w,1e-9)))
def solve_bias(stack, mats, npts=700):
    total_nm = sum(stack["thickness_nm"]); x_nm = np.linspace(0,total_nm,npts); boundaries = np.cumsum(stack["thickness_nm"]); layers=[]
    for xi in x_nm:
        idx = int(np.searchsorted(boundaries, xi, side="right")); idx = min(idx, len(stack["layers"])-1); layers.append(stack["layers"][idx])
    HOMO0 = np.array([-mats[n]["HOMO"] for n in layers], dtype=float); LUMO0 = np.array([-mats[n]["LUMO"] for n in layers], dtype=float)
    Vbi = v_bi(stack["phi_anode"], stack["phi_cathode"], stack["dipoles"]); Vnet = Vbi - stack["V_app"]
    if len(stack["layers"]) == 1:
        field = np.full_like(x_nm, Vnet/total_nm); layer_fields=[float(field[0])]
    else:
        t1,t2 = stack["thickness_nm"]; eps1 = mats[stack["layers"][0]]["eps_r"]; eps2 = mats[stack["layers"][1]]["eps_r"]; denom = t1/eps1 + t2/eps2; F1 = Vnet/denom/eps1; F2 = Vnet/denom/eps2
        field = np.where(x_nm <= t1, F1, F2); layer_fields=[float(F1),float(F2)]
    phi = np.zeros_like(x_nm)
    for i in range(1, len(x_nm)): phi[i] = phi[i-1] + field[i-1]*(x_nm[i]-x_nm[i-1])
    width=max(2.0,0.08*total_nm); bias_shift = 0.08*total_nm*np.tanh(max(stack["V_app"],0.0)/max(abs(Vbi),1e-9)); hole = logistic(x_nm, 0.35*total_nm+0.5*bias_shift, width); electron = logistic_rise(x_nm, 0.65*total_nm-0.5*bias_shift, width)
    if len(stack["layers"]) == 2:
        l1,l2 = stack["layers"]; hb = max(0.0, mats[l2]["HOMO"]-mats[l1]["HOMO"]); eb = max(0.0, mats[l1]["LUMO"]-mats[l2]["LUMO"]); mask2 = x_nm > stack["thickness_nm"][0]; mask1 = x_nm <= stack["thickness_nm"][0]
        if hb > 0: hole[mask2] *= np.exp(-hb/0.12)
        if eb > 0: electron[mask1] *= np.exp(-eb/0.12)
        interface = stack["thickness_nm"][0]; accum_interface = np.exp(-0.5*((x_nm-interface)/max(1.5,0.05*total_nm))**2) * (hb+eb+1e-6)
    else:
        accum_interface = np.zeros_like(x_nm)
    accum_h = hole*(1+0.5*max(stack["V_app"],0.0)); accum_e = electron*(1+0.5*max(stack["V_app"],0.0)); total_acc = accum_h+accum_e+accum_interface; total_acc = total_acc/np.max(total_acc) if np.max(total_acc)>0 else total_acc; exciton = hole*electron; exciton = exciton/np.max(exciton) if np.max(exciton)>0 else exciton
    total_drop = float(phi[-1]-phi[0]); profiles={"x_nm":x_nm,"phi_V":phi,"Evac_eV":-phi,"HOMO_eV":HOMO0-phi,"LUMO_eV":LUMO0-phi,"field_V_per_nm":field,"hole_tendency":hole,"electron_tendency":electron,"total_accumulation_tendency":total_acc,"exciton_tendency":exciton}
    summary={"description":stack["description"],"mode":stack["mode"],"layers":stack["layers"],"thickness_nm":stack["thickness_nm"],"phi_anode_eV":stack["phi_anode"],"phi_cathode_eV":stack["phi_cathode"],"V_app_V":stack["V_app"],"V_bi_eff_V":float(Vbi),"V_net_V":float(Vnet),"field_V_per_nm":layer_fields,"band_tilt_eV_per_nm":[abs(v) for v in layer_fields],"total_energy_drop_eV":abs(total_drop),"current_proxy":float(np.max(exciton)),"likely_charge_accumulation_position_nm":float(x_nm[int(np.argmax(total_acc))]),"likely_exciton_position_nm":float(x_nm[int(np.argmax(exciton))])}
    return summary, profiles
def add_info_box(ax, summary):
    txt=[f"V_app = {summary['V_app_V']:.2f} V",f"V_bi,eff = {summary['V_bi_eff_V']:.2f} V",f"V_net = {summary['V_net_V']:.2f} V"]
    if summary["mode"]=="single": txt += [f"t = {summary['thickness_nm'][0]:.1f} nm",f"|E| = {abs(summary['field_V_per_nm'][0]):.4f} V/nm",f"Band tilt = {abs(summary['band_tilt_eV_per_nm'][0]):.4f} eV/nm"]
    else: txt += [f"t1 = {summary['thickness_nm'][0]:.1f} nm, t2 = {summary['thickness_nm'][1]:.1f} nm",f"|E1| = {abs(summary['field_V_per_nm'][0]):.4f} V/nm",f"|E2| = {abs(summary['field_V_per_nm'][1]):.4f} V/nm",f"Tilt1 = {abs(summary['band_tilt_eV_per_nm'][0]):.4f} eV/nm",f"Tilt2 = {abs(summary['band_tilt_eV_per_nm'][1]):.4f} eV/nm"]
    txt.append(f"ΔE across stack = {summary['total_energy_drop_eV']:.2f} eV")
    ax.text(0.98,0.98,"\n".join(txt), transform=ax.transAxes, va="top", ha="right", bbox=dict(boxstyle="round", facecolor="white", alpha=0.85), fontsize=9)
def add_field_arrow(ax, profiles):
    x=profiles["x_nm"]; ymid=0.5*(float(np.min(profiles["HOMO_eV"]))+float(np.max(profiles["LUMO_eV"]))); direction=-1 if profiles["field_V_per_nm"][len(profiles["field_V_per_nm"])//2] > 0 else 1; x0=0.25*max(x); x1=x0+direction*0.20*max(x)
    ax.annotate("", xy=(x1, ymid), xytext=(x0, ymid), arrowprops=dict(arrowstyle="->", lw=2)); ax.text((x0+x1)/2, ymid+0.15, "Internal electric field", ha="center", fontsize=9)
def plot_single(summary, profiles, export_prefix=None, show=True):
    fig, axes = plt.subplots(2,1, figsize=(10,8), sharex=True)
    axes[0].plot(profiles["x_nm"], profiles["Evac_eV"], "--", linewidth=2, label="Evac"); axes[0].plot(profiles["x_nm"], profiles["HOMO_eV"], linewidth=2.4, label="HOMO"); axes[0].plot(profiles["x_nm"], profiles["LUMO_eV"], linewidth=2.4, label="LUMO")
    axes[0].set_ylabel("Energy (eV)"); axes[0].set_title(f"Stage 02 bias | {summary['description']}"); axes[0].grid(True, alpha=0.3); axes[0].legend(); add_field_arrow(axes[0], profiles); add_info_box(axes[0], summary)
    axes[1].plot(profiles["x_nm"], profiles["hole_tendency"], label="hole tendency"); axes[1].plot(profiles["x_nm"], profiles["electron_tendency"], label="electron tendency"); axes[1].plot(profiles["x_nm"], profiles["total_accumulation_tendency"], label="accumulation"); axes[1].plot(profiles["x_nm"], profiles["exciton_tendency"], label="exciton tendency")
    axes[1].set_xlabel("Position (nm)"); axes[1].set_ylabel("Normalized tendency"); axes[1].grid(True, alpha=0.3); axes[1].legend(); plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)
def plot_sweep(rows, export_prefix=None, show=True):
    v=[r["V_app_V"] for r in rows]; fig, axes = plt.subplots(3,1, figsize=(8,9), sharex=True)
    axes[0].plot(v, [r["current_proxy"] for r in rows], marker="o"); axes[0].set_ylabel("Current proxy")
    axes[1].plot(v, [r["likely_charge_accumulation_position_nm"] for r in rows], marker="o"); axes[1].set_ylabel("Charge accum. pos. (nm)")
    axes[2].plot(v, [r["likely_exciton_position_nm"] for r in rows], marker="o"); axes[2].set_ylabel("Exciton pos. (nm)"); axes[2].set_xlabel("Applied voltage (V)")
    for ax in axes: ax.grid(True, alpha=0.3)
    plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)
def main():
    p = argparse.ArgumentParser(description="Stage 02 — applied bias"); p.add_argument("--custom-file", default="custom12.py"); p.add_argument("--export", default=None); p.add_argument("--no-show", action="store_true"); p.add_argument("--list-materials", action="store_true"); p.add_argument("--list-scenarios", action="store_true")
    sub = p.add_subparsers(dest="mode")
    ps = sub.add_parser("single"); ps.add_argument("material"); ps.add_argument("--phi-anode", type=float, default=5.1); ps.add_argument("--phi-cathode", type=float, default=3.0); ps.add_argument("--thickness", type=float, default=None); ps.add_argument("--voltage", type=float, default=0.0); ps.add_argument("--sweep", action="store_true"); ps.add_argument("--v-start", type=float, default=0.0); ps.add_argument("--v-stop", type=float, default=4.0); ps.add_argument("--npts-v", type=int, default=5)
    pb = sub.add_parser("bilayer"); pb.add_argument("scenario"); pb.add_argument("--phi-anode", type=float, default=None); pb.add_argument("--phi-cathode", type=float, default=None); pb.add_argument("--voltage", type=float, default=0.0); pb.add_argument("--t1", type=float, default=None); pb.add_argument("--t2", type=float, default=None); pb.add_argument("--sweep", action="store_true"); pb.add_argument("--v-start", type=float, default=0.0); pb.add_argument("--v-stop", type=float, default=4.0); pb.add_argument("--npts-v", type=int, default=5)
    args = p.parse_args(); mats = all_materials(args.custom_file)
    if args.list_materials: list_materials(mats); return
    if args.list_scenarios: list_scenarios(); return
    if args.mode is None: p.print_help(); return
    voltages = np.linspace(args.v_start, args.v_stop, args.npts_v) if getattr(args, "sweep", False) else [args.voltage]; rows=[]; last_profiles=None; export_prefix=None
    if args.export: out = ensure_outdir(args.export); export_prefix = str(out / f"stage02_{args.mode}")
    for V in voltages:
        if args.mode=="single":
            validate_material(args.material, mats); thickness = default_thickness(args.material, mats, 80.0) if args.thickness is None else args.thickness; stack = build_single(args.material, thickness, args.phi_anode, args.phi_cathode, float(V))
        else:
            stack = build_bilayer(args.scenario, mats, args.phi_anode, args.phi_cathode, float(V), args.t1, args.t2)
        summary, profiles = solve_bias(stack, mats); rows.append(summary); last_profiles=profiles
        if export_prefix:
            tag = f"{export_prefix}_{summary['V_app_V']:.2f}V".replace(".","p"); save_json(f"{tag}_summary.json", summary); save_csv_dict_of_arrays(f"{tag}_profiles.csv", profiles)
    print(rows[-1])
    if export_prefix: save_csv_rows(f"{export_prefix}_sweep_summary.csv", rows, fieldnames=list(rows[0].keys()))
    if len(rows)==1: plot_single(rows[0], last_profiles, export_prefix=f"{export_prefix}_figure" if export_prefix else None, show=not args.no_show)
    else: plot_sweep(rows, export_prefix=f"{export_prefix}_sweep" if export_prefix else None, show=not args.no_show)
if __name__ == "__main__":
    main()
