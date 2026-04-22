import argparse, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
sys.path.append(str(Path(__file__).resolve().parents[1]))
from common.materials import all_materials, list_materials, list_scenarios, SCENARIOS, validate_material, default_thickness
from common.io_utils import ensure_outdir, save_json, save_csv_rows

def v_bi(phi_anode, phi_cathode, dipoles): return (phi_anode - phi_cathode) - sum(dipoles)
def build_single(material, thickness_nm, phi_anode, phi_cathode, voltage): return {"mode":"single","layers":[material],"thickness_nm":[float(thickness_nm)],"phi_anode":phi_anode,"phi_cathode":phi_cathode,"dipoles":[0.0,0.0,0.0],"V_app":voltage,"description":f"Single layer {material}"}
def build_bilayer(scenario, mats, phi_anode=None, phi_cathode=None, voltage=0.0, t1=None, t2=None):
    s = dict(SCENARIOS[scenario]); layer1=s["layer1"]; layer2=s["layer2"]; t1_use = s["t1_nm"] if t1 is None else float(t1); t2_use = s["t2_nm"] if t2 is None else float(t2)
    if scenario == "custom1_custom2": t1_use = default_thickness(layer1, mats, t1_use) if t1 is None else float(t1); t2_use = default_thickness(layer2, mats, t2_use) if t2 is None else float(t2)
    return {"mode":"bilayer","layers":[layer1,layer2],"thickness_nm":[t1_use,t2_use],"phi_anode":s["phi_anode"] if phi_anode is None else phi_anode,"phi_cathode":s["phi_cathode"] if phi_cathode is None else phi_cathode,"dipoles":[s["dipole_a"],s["dipole_12"],s["dipole_c"]],"V_app":voltage,"description":s["description"]}
def effective_barrier(delta, beta, V): return max(0.0, delta - beta*max(V,0.0))
def injection(J0, delta_eff, kT_eff): return J0 * np.exp(-delta_eff / max(kT_eff,1e-9))
def hmean(thicks, mus):
    thicks = np.array(thicks, dtype=float); mus = np.array(mus, dtype=float)
    return np.sum(thicks) / np.sum(thicks / np.maximum(mus,1e-30))
def solve_injection(stack, mats, J0_h=1.0, J0_e=1.0, beta_h=0.25, beta_e=0.25, gamma_h=0.12, gamma_e=0.12, kT_eff=0.12):
    Vbi = v_bi(stack["phi_anode"], stack["phi_cathode"], stack["dipoles"]); Vnet = Vbi - stack["V_app"]
    l1 = mats[stack["layers"][0]]; lN = mats[stack["layers"][-1]]
    dh = max(0.0, l1["HOMO"] - stack["phi_anode"]); de = max(0.0, stack["phi_cathode"] - lN["LUMO"])
    dh_eff = effective_barrier(dh, beta_h, stack["V_app"]); de_eff = effective_barrier(de, beta_e, stack["V_app"])
    Jh = injection(J0_h, dh_eff, kT_eff); Je = injection(J0_e, de_eff, kT_eff)
    mu_h_eff = hmean(stack["thickness_nm"], [mats[n]["mu_h"] for n in stack["layers"]]); mu_e_eff = hmean(stack["thickness_nm"], [mats[n]["mu_e"] for n in stack["layers"]])
    Th = Jh * mu_h_eff; Te = Je * mu_e_eff
    if len(stack["layers"]) == 2:
        a = mats[stack["layers"][0]]; b = mats[stack["layers"][1]]; d_h_12 = max(0.0, b["HOMO"] - a["HOMO"]); d_e_12 = max(0.0, a["LUMO"] - b["LUMO"]); Th *= np.exp(-d_h_12 / gamma_h); Te *= np.exp(-d_e_12 / gamma_e)
    else:
        d_h_12 = 0.0; d_e_12 = 0.0
    Jproxy = min(Th, Te); balance = min(Th, Te) / max(Th, Te) if max(Th, Te) > 0 else 0.0
    total_nm = sum(stack["thickness_nm"]); x_nm = np.linspace(0.0, total_nm, 400); width = max(2.0, 0.08*total_nm); hole = 1.0/(1.0 + np.exp((x_nm - (0.35*total_nm + 0.05*total_nm*np.tanh(stack["V_app"])))/width)); elec = 1.0/(1.0 + np.exp(-(x_nm - (0.65*total_nm - 0.05*total_nm*np.tanh(stack["V_app"])))/width)); hole *= Th / max(Th, Te, 1e-30); elec *= Te / max(Th, Te, 1e-30)
    if len(stack["layers"]) == 2:
        x0 = stack["thickness_nm"][0]; inter = np.exp(-0.5*((x_nm-x0)/max(1.5,0.05*total_nm))**2) * (d_h_12 + d_e_12 + 1e-6)
    else:
        inter = np.zeros_like(x_nm)
    accum = hole + elec + inter; accum = accum/np.max(accum) if np.max(accum)>0 else accum; exciton = hole*elec; exciton = exciton/np.max(exciton) if np.max(exciton)>0 else exciton
    summary={"description":stack["description"],"mode":stack["mode"],"layers":stack["layers"],"thickness_nm":stack["thickness_nm"],"phi_anode_eV":stack["phi_anode"],"phi_cathode_eV":stack["phi_cathode"],"V_app_V":stack["V_app"],"V_bi_eff_V":Vbi,"V_net_V":Vnet,"hole_barrier_eV":dh,"electron_barrier_eV":de,"hole_barrier_eff_eV":dh_eff,"electron_barrier_eff_eV":de_eff,"Jh_inj":Jh,"Je_inj":Je,"Throughput_h":Th,"Throughput_e":Te,"Current_proxy":Jproxy,"Charge_balance":balance,"interface_hole_barrier_eV":d_h_12,"interface_electron_barrier_eV":d_e_12,"likely_charge_accumulation_position_nm":float(x_nm[int(np.argmax(accum))]),"likely_exciton_position_nm":float(x_nm[int(np.argmax(exciton))])}
    profiles={"x_nm":x_nm,"hole_presence_tendency":hole,"electron_presence_tendency":elec,"total_accumulation_tendency":accum,"exciton_tendency":exciton}
    return summary, profiles
def plot_single(summary, profiles, export_prefix=None, show=True):
    labels=["Jh_inj","Je_inj","Throughput_h","Throughput_e","Current proxy","Charge balance"]; vals=[summary["Jh_inj"],summary["Je_inj"],summary["Throughput_h"],summary["Throughput_e"],summary["Current_proxy"],summary["Charge_balance"]]
    fig, axes = plt.subplots(2,1, figsize=(10,8))
    axes[0].bar(labels, vals); axes[0].set_yscale("log"); axes[0].set_title(f"Stage 03 injection + mobility | {summary['description']} | V={summary['V_app_V']:.2f} V"); axes[0].grid(True, axis="y", alpha=0.3); axes[0].tick_params(axis="x", rotation=25)
    txt=[f"V_bi,eff = {summary['V_bi_eff_V']:.2f} V",f"Hole barrier = {summary['hole_barrier_eV']:.2f} eV",f"Electron barrier = {summary['electron_barrier_eV']:.2f} eV"]
    axes[0].text(0.98,0.98,"\n".join(txt), transform=axes[0].transAxes, va="top", ha="right", bbox=dict(boxstyle="round", facecolor="white", alpha=0.85), fontsize=9)
    axes[1].plot(profiles["x_nm"], profiles["hole_presence_tendency"], label="hole presence"); axes[1].plot(profiles["x_nm"], profiles["electron_presence_tendency"], label="electron presence"); axes[1].plot(profiles["x_nm"], profiles["total_accumulation_tendency"], label="accumulation"); axes[1].plot(profiles["x_nm"], profiles["exciton_tendency"], label="exciton tendency"); axes[1].set_xlabel("Position (nm)"); axes[1].grid(True, alpha=0.3); axes[1].legend()
    plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)
def plot_sweep(rows, export_prefix=None, show=True):
    v=[r["V_app_V"] for r in rows]; fig, axes = plt.subplots(4,1, figsize=(8,10), sharex=True)
    axes[0].plot(v, [r["Jh_inj"] for r in rows], marker="o", label="Jh_inj"); axes[0].plot(v, [r["Je_inj"] for r in rows], marker="o", label="Je_inj"); axes[0].set_yscale("log"); axes[0].legend()
    axes[1].plot(v, [r["Current_proxy"] for r in rows], marker="o"); axes[1].set_ylabel("Current proxy")
    axes[2].plot(v, [r["Charge_balance"] for r in rows], marker="o"); axes[2].set_ylabel("Charge balance")
    axes[3].plot(v, [r["likely_exciton_position_nm"] for r in rows], marker="o", label="exciton pos."); axes[3].plot(v, [r["likely_charge_accumulation_position_nm"] for r in rows], marker="o", label="accum pos."); axes[3].legend(); axes[3].set_xlabel("Applied voltage (V)")
    for ax in axes: ax.grid(True, alpha=0.3)
    plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)
def main():
    p = argparse.ArgumentParser(description="Stage 03 — injection and mobility asymmetry"); p.add_argument("--custom-file", default="custom12.py"); p.add_argument("--export", default=None); p.add_argument("--no-show", action="store_true"); p.add_argument("--list-materials", action="store_true"); p.add_argument("--list-scenarios", action="store_true"); p.add_argument("--J0-h", type=float, default=1.0); p.add_argument("--J0-e", type=float, default=1.0); p.add_argument("--beta-h", type=float, default=0.25); p.add_argument("--beta-e", type=float, default=0.25); p.add_argument("--gamma-h", type=float, default=0.12); p.add_argument("--gamma-e", type=float, default=0.12); p.add_argument("--kT-eff", type=float, default=0.12)
    sub = p.add_subparsers(dest="mode")
    ps = sub.add_parser("single"); ps.add_argument("material"); ps.add_argument("--phi-anode", type=float, default=5.1); ps.add_argument("--phi-cathode", type=float, default=3.0); ps.add_argument("--thickness", type=float, default=None); ps.add_argument("--voltage", type=float, default=0.0); ps.add_argument("--sweep", action="store_true"); ps.add_argument("--v-start", type=float, default=0.0); ps.add_argument("--v-stop", type=float, default=4.0); ps.add_argument("--npts-v", type=int, default=5); ps.add_argument("--J0-h", type=float, default=1.0); ps.add_argument("--J0-e", type=float, default=1.0); ps.add_argument("--beta-h", type=float, default=0.25); ps.add_argument("--beta-e", type=float, default=0.25); ps.add_argument("--gamma-h", type=float, default=0.12); ps.add_argument("--gamma-e", type=float, default=0.12); ps.add_argument("--kT-eff", type=float, default=0.12)
    pb = sub.add_parser("bilayer"); pb.add_argument("scenario"); pb.add_argument("--phi-anode", type=float, default=None); pb.add_argument("--phi-cathode", type=float, default=None); pb.add_argument("--voltage", type=float, default=0.0); pb.add_argument("--t1", type=float, default=None); pb.add_argument("--t2", type=float, default=None); pb.add_argument("--sweep", action="store_true"); pb.add_argument("--v-start", type=float, default=0.0); pb.add_argument("--v-stop", type=float, default=4.0); pb.add_argument("--npts-v", type=int, default=5); pb.add_argument("--J0-h", type=float, default=1.0); pb.add_argument("--J0-e", type=float, default=1.0); pb.add_argument("--beta-h", type=float, default=0.25); pb.add_argument("--beta-e", type=float, default=0.25); pb.add_argument("--gamma-h", type=float, default=0.12); pb.add_argument("--gamma-e", type=float, default=0.12); pb.add_argument("--kT-eff", type=float, default=0.12)
    args = p.parse_args(); mats = all_materials(args.custom_file)
    if args.list_materials: list_materials(mats); return
    if args.list_scenarios: list_scenarios(); return
    if args.mode is None: p.print_help(); return
    voltages=np.linspace(args.v_start, args.v_stop, args.npts_v) if getattr(args, "sweep", False) else [args.voltage]; rows=[]; last_profiles=None; export_prefix=None
    if args.export: out = ensure_outdir(args.export); export_prefix = str(out / f"stage03_{args.mode}")
    for V in voltages:
        if args.mode=="single":
            validate_material(args.material, mats); thickness = default_thickness(args.material, mats, 80.0) if args.thickness is None else args.thickness; stack = build_single(args.material, thickness, args.phi_anode, args.phi_cathode, float(V))
        else:
            stack = build_bilayer(args.scenario, mats, args.phi_anode, args.phi_cathode, float(V), args.t1, args.t2)
        summary, profiles = solve_injection(stack, mats, J0_h=args.J0_h, J0_e=args.J0_e, beta_h=args.beta_h, beta_e=args.beta_e, gamma_h=args.gamma_h, gamma_e=args.gamma_e, kT_eff=args.kT_eff); rows.append(summary); last_profiles=profiles
        if export_prefix: tag=f"{export_prefix}_{summary['V_app_V']:.2f}V".replace(".","p"); save_json(f"{tag}_summary.json", summary)
    print(rows[-1])
    if export_prefix: save_csv_rows(f"{export_prefix}_summary.csv", rows, fieldnames=list(rows[0].keys()))
    if len(rows)==1: plot_single(rows[0], last_profiles, export_prefix=f"{export_prefix}_figure" if export_prefix else None, show=not args.no_show)
    else: plot_sweep(rows, export_prefix=f"{export_prefix}_sweep" if export_prefix else None, show=not args.no_show)
if __name__ == "__main__":
    main()
