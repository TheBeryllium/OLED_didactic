import argparse, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
sys.path.append(str(Path(__file__).resolve().parents[1]))
from common.materials import all_materials, list_materials, list_scenarios, SCENARIOS, validate_material, default_thickness
from common.io_utils import ensure_outdir, save_json, save_csv_dict_of_arrays, save_csv_rows

q = 1.602176634e-19
eps0 = 8.8541878128e-12
k_B = 1.380649e-23
try:
    from scipy.optimize import least_squares
except Exception:
    least_squares = None

def v_bi(phi_anode, phi_cathode, dipoles): return (phi_anode - phi_cathode) - sum(dipoles)
def build_single(material, thickness_nm, phi_anode, phi_cathode, voltage): return {"mode":"single","layers":[material],"thickness_nm":[float(thickness_nm)],"phi_anode":phi_anode,"phi_cathode":phi_cathode,"dipoles":[0.0,0.0,0.0],"V_app":voltage,"description":f"Single layer {material}"}
def build_bilayer(scenario, mats, phi_anode=None, phi_cathode=None, voltage=0.0, t1=None, t2=None):
    s = dict(SCENARIOS[scenario]); layer1=s["layer1"]; layer2=s["layer2"]; t1_use=s["t1_nm"] if t1 is None else float(t1); t2_use=s["t2_nm"] if t2 is None else float(t2)
    if scenario == "custom1_custom2": t1_use = default_thickness(layer1, mats, t1_use) if t1 is None else float(t1); t2_use = default_thickness(layer2, mats, t2_use) if t2 is None else float(t2)
    return {"mode":"bilayer","layers":[layer1,layer2],"thickness_nm":[t1_use,t2_use],"phi_anode":s["phi_anode"] if phi_anode is None else phi_anode,"phi_cathode":s["phi_cathode"] if phi_cathode is None else phi_cathode,"dipoles":[s["dipole_a"],s["dipole_12"],s["dipole_c"]],"V_app":voltage,"description":s["description"]}
def stack_profiles(stack, mats, n_points):
    thickness_m=np.array(stack["thickness_nm"], dtype=float)*1e-9; total_m=float(np.sum(thickness_m)); x=np.linspace(0.0,total_m,int(n_points)); boundaries=np.cumsum(thickness_m); layer_names=[]
    for xi in x:
        idx=int(np.searchsorted(boundaries, xi, side="right")); idx=min(idx, len(stack["layers"])-1); layer_names.append(stack["layers"][idx])
    eps_r=np.array([mats[n]["eps_r"] for n in layer_names], dtype=float); mu_h=np.array([mats[n]["mu_h"] for n in layer_names], dtype=float)*1e-4; mu_e=np.array([mats[n]["mu_e"] for n in layer_names], dtype=float)*1e-4; HOMO=np.array([mats[n]["HOMO"] for n in layer_names], dtype=float); LUMO=np.array([mats[n]["LUMO"] for n in layer_names], dtype=float)
    return x, eps_r, mu_h, mu_e, HOMO, LUMO
def solve_transport(stack, mats, n_points=81, temperature_K=300.0, Nc=1e26, Nv=1e26, recombination_B=1e-16, solver_max_nfev=400):
    if least_squares is None: raise RuntimeError("scipy is required for Stage 04. Please install scipy.")
    x, eps_r, mu_h, mu_e, HOMO, LUMO = stack_profiles(stack, mats, n_points); dx=x[1]-x[0]; Vt=k_B*temperature_K/q; Vbi=v_bi(stack["phi_anode"], stack["phi_cathode"], stack["dipoles"]); Vnet=Vbi-stack["V_app"]; phi_left_bc, phi_right_bc = 0.0, Vnet
    dh_left=max(0.0,HOMO[0]-stack["phi_anode"]); de_left=max(0.0,stack["phi_anode"]-LUMO[0]); dh_right=max(0.0,HOMO[-1]-stack["phi_cathode"]); de_right=max(0.0,stack["phi_cathode"]-LUMO[-1]); n_left=max(Nc*np.exp(-de_left/Vt),1e5); p_left=max(Nv*np.exp(-dh_left/Vt),1e5); n_right=max(Nc*np.exp(-de_right/Vt),1e5); p_right=max(Nv*np.exp(-dh_right/Vt),1e5)
    phi0=np.linspace(phi_left_bc, phi_right_bc, len(x)); u0=np.linspace(np.log(n_left/Nc), np.log(n_right/Nc), len(x)); v0=np.linspace(np.log(p_left/Nv), np.log(p_right/Nv), len(x)); M=len(x)-2; y0=np.concatenate([phi0[1:-1], u0[1:-1], v0[1:-1]])
    Eg_ref=max(HOMO[0]-LUMO[0],0.2); n_i=np.sqrt(Nc*Nv)*np.exp(-0.5*Eg_ref/Vt)
    def residual(y):
        phi=np.empty_like(x); u=np.empty_like(x); v=np.empty_like(x); phi[0],phi[-1]=phi_left_bc,phi_right_bc; phi[1:-1]=y[:M]; u[0],u[-1]=np.log(n_left/Nc),np.log(n_right/Nc); u[1:-1]=y[M:2*M]; v[0],v[-1]=np.log(p_left/Nv),np.log(p_right/Nv); v[1:-1]=y[2*M:]; n=Nc*np.exp(u); p=Nv*np.exp(v)
        eps_edge=0.5*(eps_r[:-1]+eps_r[1:]); res=[]
        for i in range(1,len(x)-1):
            left_flux=eps0*eps_edge[i-1]*(phi[i]-phi[i-1])/dx; right_flux=eps0*eps_edge[i]*(phi[i+1]-phi[i])/dx; rho=q*(p[i]-n[i]); res.append(((right_flux-left_flux)/dx + rho)/(q*Nc))
        Dn=mu_e*Vt; Dp=mu_h*Vt; E_edge=-(phi[1:]-phi[:-1])/dx; n_avg=0.5*(n[1:]+n[:-1]); p_avg=0.5*(p[1:]+p[:-1]); Jn=q*mu_e[:-1]*n_avg*E_edge + q*Dn[:-1]*(n[1:]-n[:-1])/dx; Jp=q*mu_h[:-1]*p_avg*E_edge - q*Dp[:-1]*(p[1:]-p[:-1])/dx; R=recombination_B*(n*p-n_i**2)
        for i in range(1,len(x)-1): res.append((((Jn[i]-Jn[i-1])/dx)+q*R[i])/(q*Nc*1e6)); res.append((((Jp[i]-Jp[i-1])/dx)-q*R[i])/(q*Nv*1e6))
        return np.array(res, dtype=float)
    sol=least_squares(residual, y0, max_nfev=int(solver_max_nfev), xtol=1e-8, ftol=1e-8, gtol=1e-8)
    phi=np.empty_like(x); u=np.empty_like(x); v=np.empty_like(x); phi[0],phi[-1]=phi_left_bc,phi_right_bc; phi[1:-1]=sol.x[:M]; u[0],u[-1]=np.log(n_left/Nc),np.log(n_right/Nc); u[1:-1]=sol.x[M:2*M]; v[0],v[-1]=np.log(p_left/Nv),np.log(p_right/Nv); v[1:-1]=sol.x[2*M:]
    n=Nc*np.exp(u); p=Nv*np.exp(v); E=-np.gradient(phi,x); Dn=mu_e*Vt; Dp=mu_h*Vt; E_edge=-(phi[1:]-phi[:-1])/dx; n_avg=0.5*(n[1:]+n[:-1]); p_avg=0.5*(p[1:]+p[:-1]); Jn=q*mu_e[:-1]*n_avg*E_edge + q*Dn[:-1]*(n[1:]-n[:-1])/dx; Jp=q*mu_h[:-1]*p_avg*E_edge - q*Dp[:-1]*(p[1:]-p[:-1])/dx; Jtot=Jn+Jp; rho=q*(p-n); R=recombination_B*(n*p-n_i**2)
    Evac=-phi; HOMO_curve=-HOMO-phi; LUMO_curve=-LUMO-phi; hole_acc=p/np.max(p) if np.max(p)>0 else p; elec_acc=n/np.max(n) if np.max(n)>0 else n; total_acc=np.abs(rho); total_acc=total_acc/np.max(total_acc) if np.max(total_acc)>0 else total_acc; exciton=n*p; exciton=exciton/np.max(exciton) if np.max(exciton)>0 else exciton
    summary={"description":stack["description"],"mode":stack["mode"],"layers":stack["layers"],"thickness_nm":stack["thickness_nm"],"phi_anode_eV":stack["phi_anode"],"phi_cathode_eV":stack["phi_cathode"],"V_app_V":stack["V_app"],"V_bi_eff_V":float(Vbi),"V_net_V":float(Vnet),"temperature_K":float(temperature_K),"solver_success":bool(sol.success),"solver_message":str(sol.message),"Jn_mean_A_per_m2":float(np.mean(Jn)),"Jp_mean_A_per_m2":float(np.mean(Jp)),"Jtot_mean_A_per_m2":float(np.mean(Jtot)),"Jtot_std_A_per_m2":float(np.std(Jtot)),"likely_charge_accumulation_position_nm":float((x*1e9)[int(np.argmax(total_acc))]),"likely_exciton_position_nm":float((x*1e9)[int(np.argmax(exciton))])}
    profiles={"x_nm":x*1e9,"phi_V":phi,"E_V_per_m":E,"Evac_eV":Evac,"HOMO_eV":HOMO_curve,"LUMO_eV":LUMO_curve,"n_m3":n,"p_m3":p,"rho_C_per_m3":rho,"R_m3s":R,"hole_accumulation_tendency":hole_acc,"electron_accumulation_tendency":elec_acc,"total_accumulation_tendency":total_acc,"exciton_tendency":exciton}
    return summary, profiles
def add_transport_box(ax, summary):
    txt=["Potential φ(x) [V] = blue (left axis)","Electric field E(x) [V/m] = orange (right axis)",f"V_app = {summary['V_app_V']:.2f} V",f"V_bi,eff = {summary['V_bi_eff_V']:.2f} V",f"V_net = {summary['V_net_V']:.2f} V",f"Jtot ≈ {summary['Jtot_mean_A_per_m2']:.3e} A/m²","E(x) = - dφ/dx"]
    ax.text(0.98,0.98,"\n".join(txt), transform=ax.transAxes, va="top", ha="right", bbox=dict(boxstyle="round", facecolor="white", alpha=0.85), fontsize=8.8)
def plot_single(summary, profiles, export_prefix=None, show=True):
    fig, axes=plt.subplots(3,1, figsize=(10,11), sharex=True)
    axes[0].plot(profiles["x_nm"], profiles["Evac_eV"], "--", linewidth=2, label="Evac"); axes[0].plot(profiles["x_nm"], profiles["HOMO_eV"], linewidth=2.4, label="HOMO"); axes[0].plot(profiles["x_nm"], profiles["LUMO_eV"], linewidth=2.4, label="LUMO"); axes[0].set_ylabel("Energy (eV)"); axes[0].set_title(f"Stage 04 transport | {summary['description']}"); axes[0].grid(True, alpha=0.3); axes[0].legend()
    axes[1].plot(profiles["x_nm"], profiles["phi_V"], label="Potential φ(x) [V]", color="C0"); ax2=axes[1].twinx(); ax2.plot(profiles["x_nm"], profiles["E_V_per_m"], label="Electric field E(x) [V/m]", color="C1"); axes[1].set_ylabel("Potential φ (V)", color="C0"); ax2.set_ylabel("Electric field E (V/m)", color="C1"); axes[1].tick_params(axis="y", colors="C0"); ax2.tick_params(axis="y", colors="C1"); axes[1].grid(True, alpha=0.3); add_transport_box(axes[1], summary); h1,l1=axes[1].get_legend_handles_labels(); h2,l2=ax2.get_legend_handles_labels(); axes[1].legend(h1+h2,l1+l2, loc="lower left", fontsize=8)
    axes[2].semilogy(profiles["x_nm"], profiles["n_m3"], label="n(x)"); axes[2].semilogy(profiles["x_nm"], profiles["p_m3"], label="p(x)"); axes[2].plot(profiles["x_nm"], profiles["total_accumulation_tendency"], label="|charge accumulation|"); axes[2].plot(profiles["x_nm"], profiles["exciton_tendency"], label="exciton tendency"); axes[2].set_xlabel("Position (nm)"); axes[2].set_ylabel("Density / tendency"); axes[2].grid(True, alpha=0.3); axes[2].legend(); plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)
def plot_sweep(rows, export_prefix=None, show=True):
    v=[r["V_app_V"] for r in rows]; fig, axes=plt.subplots(4,1, figsize=(8,10), sharex=True)
    axes[0].plot(v, [r["Jtot_mean_A_per_m2"] for r in rows], marker="o"); axes[0].set_yscale("log"); axes[0].set_ylabel("Jtot (A/m²)")
    axes[1].plot(v, [r["likely_charge_accumulation_position_nm"] for r in rows], marker="o"); axes[1].set_ylabel("Charge pos. (nm)")
    axes[2].plot(v, [r["likely_exciton_position_nm"] for r in rows], marker="o"); axes[2].set_ylabel("Exciton pos. (nm)")
    axes[3].plot(v, [r["Jtot_std_A_per_m2"] for r in rows], marker="o"); axes[3].set_ylabel("J std"); axes[3].set_xlabel("Applied voltage (V)")
    for ax in axes: ax.grid(True, alpha=0.3)
    plt.tight_layout()
    if export_prefix:
        for ext in ("png","pdf","svg"): fig.savefig(f"{export_prefix}.{ext}", dpi=300, bbox_inches="tight")
    if show: plt.show()
    else: plt.close(fig)
def main():
    p=argparse.ArgumentParser(description="Stage 04 — 1D transport solver"); p.add_argument("--custom-file", default="custom12.py"); p.add_argument("--export", default=None); p.add_argument("--no-show", action="store_true"); p.add_argument("--list-materials", action="store_true"); p.add_argument("--list-scenarios", action="store_true"); p.add_argument("--temperature", type=float, default=300.0); p.add_argument("--Nc", type=float, default=1e26); p.add_argument("--Nv", type=float, default=1e26); p.add_argument("--B", type=float, default=1e-16); p.add_argument("--npts", type=int, default=81); p.add_argument("--max-nfev", type=int, default=400)
    sub=p.add_subparsers(dest="mode")
    ps=sub.add_parser("single"); ps.add_argument("material"); ps.add_argument("--phi-anode", type=float, default=5.1); ps.add_argument("--phi-cathode", type=float, default=3.0); ps.add_argument("--thickness", type=float, default=None); ps.add_argument("--voltage", type=float, default=0.0); ps.add_argument("--sweep", action="store_true"); ps.add_argument("--v-start", type=float, default=0.0); ps.add_argument("--v-stop", type=float, default=4.0); ps.add_argument("--npts-v", type=int, default=5)
    pb=sub.add_parser("bilayer"); pb.add_argument("scenario"); pb.add_argument("--phi-anode", type=float, default=None); pb.add_argument("--phi-cathode", type=float, default=None); pb.add_argument("--voltage", type=float, default=0.0); pb.add_argument("--t1", type=float, default=None); pb.add_argument("--t2", type=float, default=None); pb.add_argument("--sweep", action="store_true"); pb.add_argument("--v-start", type=float, default=0.0); pb.add_argument("--v-stop", type=float, default=4.0); pb.add_argument("--npts-v", type=int, default=5)
    args=p.parse_args(); mats=all_materials(args.custom_file)
    if args.list_materials: list_materials(mats); return
    if args.list_scenarios: list_scenarios(); return
    if args.mode is None: p.print_help(); return
    voltages=np.linspace(args.v_start, args.v_stop, args.npts_v) if getattr(args, "sweep", False) else [args.voltage]; rows=[]; last_profiles=None; export_prefix=None
    if args.export: out=ensure_outdir(args.export); export_prefix=str(out / f"stage04_{args.mode}")
    for V in voltages:
        if args.mode=="single":
            validate_material(args.material, mats); thickness=default_thickness(args.material, mats, 80.0) if args.thickness is None else args.thickness; stack=build_single(args.material, thickness, args.phi_anode, args.phi_cathode, float(V))
        else:
            stack=build_bilayer(args.scenario, mats, args.phi_anode, args.phi_cathode, float(V), args.t1, args.t2)
        summary, profiles = solve_transport(stack, mats, n_points=args.npts, temperature_K=args.temperature, Nc=args.Nc, Nv=args.Nv, recombination_B=args.B, solver_max_nfev=args.max_nfev); rows.append(summary); last_profiles=profiles
        if export_prefix:
            tag=f"{export_prefix}_{summary['V_app_V']:.2f}V".replace(".","p"); save_json(f"{tag}_summary.json", summary); save_csv_dict_of_arrays(f"{tag}_profiles.csv", profiles)
    print(rows[-1])
    if export_prefix: save_csv_rows(f"{export_prefix}_summary.csv", rows, fieldnames=list(rows[0].keys()))
    if len(rows)==1: plot_single(rows[0], last_profiles, export_prefix=f"{export_prefix}_figure" if export_prefix else None, show=not args.no_show)
    else: plot_sweep(rows, export_prefix=f"{export_prefix}_sweep" if export_prefix else None, show=not args.no_show)
if __name__ == "__main__":
    main()
