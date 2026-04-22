from pathlib import Path
import importlib.util

MATERIALS = {
    "NPB": {"role":"HTL","HOMO":5.50,"LUMO":2.40,"eps_r":3.0,"mu_h":1e-3,"mu_e":1e-8,"note":"Classic hole-transport material"},
    "TCTA": {"role":"HTL/Host","HOMO":5.83,"LUMO":2.43,"eps_r":3.0,"mu_h":1e-4,"mu_e":1e-8,"note":"Hole-transport / host"},
    "CBP": {"role":"Host/EML host","HOMO":6.10,"LUMO":2.60,"eps_r":3.0,"mu_h":3e-5,"mu_e":5e-7,"note":"OLED host"},
    "TPBi": {"role":"ETL/HBL","HOMO":6.20,"LUMO":2.70,"eps_r":3.3,"mu_h":1e-8,"mu_e":1e-4,"note":"Electron-transport / hole-blocking"},
    "TmPyPB": {"role":"ETL/HBL","HOMO":6.70,"LUMO":2.80,"eps_r":3.2,"mu_h":1e-9,"mu_e":3e-4,"note":"Strong ETL / hole-blocker"},
    "mCBP_like_EML": {"role":"EML","HOMO":6.00,"LUMO":2.60,"eps_r":3.0,"mu_h":5e-6,"mu_e":5e-6,"note":"Generic emissive placeholder"},
}

SCENARIOS = {
    "HTL_EML": {"description":"HTL / EML-like bilayer","layer1":"TCTA","layer2":"CBP","t1_nm":40.0,"t2_nm":30.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.0,"dipole_c":0.0},
    "EML_ETL": {"description":"EML / ETL-like bilayer","layer1":"CBP","layer2":"TPBi","t1_nm":30.0,"t2_nm":40.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.0,"dipole_c":0.0},
    "donor_acceptor_exciplex": {"description":"Donor / acceptor exciplex-like interface","layer1":"TCTA","layer2":"TPBi","t1_nm":35.0,"t2_nm":35.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.1,"dipole_c":0.0},
    "strong_hole_blocking": {"description":"Strong hole-blocking interface","layer1":"TCTA","layer2":"TmPyPB","t1_nm":35.0,"t2_nm":35.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.0,"dipole_c":0.0},
    "electron_blocking_tendency": {"description":"Electron-blocking tendency at HTL/host interface","layer1":"NPB","layer2":"CBP","t1_nm":35.0,"t2_nm":35.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.0,"dipole_c":0.0},
    "HTL1_HTL2": {"description":"HTL1 / HTL2 bilayer","layer1":"NPB","layer2":"TCTA","t1_nm":35.0,"t2_nm":35.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.0,"dipole_c":0.0},
    "custom1_custom2": {"description":"Custom bilayer from custom12.py","layer1":"custom1","layer2":"custom2","t1_nm":35.0,"t2_nm":35.0,"phi_anode":5.1,"phi_cathode":3.0,"dipole_a":0.0,"dipole_12":0.0,"dipole_c":0.0},
}

def load_custom_materials(custom_file="custom12.py"):
    path = Path(custom_file)
    if not path.exists():
        return {}
    spec = importlib.util.spec_from_file_location("custom12", str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load custom file: {custom_file}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if not hasattr(module, "CUSTOM_MATERIALS"):
        raise AttributeError(f"{custom_file} exists but does not define CUSTOM_MATERIALS")
    return getattr(module, "CUSTOM_MATERIALS")

def all_materials(custom_file="custom12.py"):
    mats = dict(MATERIALS)
    mats.update(load_custom_materials(custom_file))
    return mats

def validate_material(name, mats):
    if name not in mats:
        raise KeyError(f"Unknown material '{name}'. Available: {list(mats.keys())}")
    required = ("HOMO","LUMO","eps_r","mu_h","mu_e")
    missing = [k for k in required if k not in mats[name]]
    if missing:
        raise ValueError(f"Material '{name}' missing keys: {missing}")

def default_thickness(material_name, mats, fallback_nm):
    d = mats.get(material_name, {})
    return float(d.get("thickness_nm", fallback_nm))

def list_materials(mats):
    print("\nAvailable materials:\n")
    for name, d in mats.items():
        t = d.get("thickness_nm", None)
        ttxt = f" | default_t={t:.1f} nm" if t is not None else ""
        print(f"  - {name:18s} | HOMO={d['HOMO']:.2f} eV | LUMO={d['LUMO']:.2f} eV | eps_r={d['eps_r']:.2f} | mu_h={d['mu_h']:.1e} | mu_e={d['mu_e']:.1e}{ttxt}")
    print()

def list_scenarios():
    print("\nAvailable bilayer scenarios:\n")
    for name, d in SCENARIOS.items():
        print(f"  - {name:28s} : {d['description']}")
    print()
