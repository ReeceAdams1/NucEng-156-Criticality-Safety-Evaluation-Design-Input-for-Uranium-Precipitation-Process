from __future__ import annotations
import csv, json, os
from pathlib import Path
import openmc

from overmass_model import build_limiting_tank_model

def latest_statepoint(run_dir: Path):
    sps = sorted(run_dir.glob("statepoint.*.h5"))
    return sps[-1] if sps else None

def read_keff(sp_path: Path):
    with openmc.StatePoint(str(sp_path)) as sp:
        k = sp.k_combined
        keff = float(k.nominal_value)
        sd   = float(k.std_dev)
    return keff, sd, keff + 2.0*sd

def main():
    here = Path(__file__).resolve().parent
    cfg = json.loads((here / "overmass_config.json").read_text(encoding="utf-8"))

    cases_dir = here / "cases"
    results_dir = here / "results"
    cases_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    out_csv = results_dir / "overmass_overconcentration_results.csv"
    threads = int(os.environ.get("OMP_NUM_THREADS", "8"))

    base_rho = float(cfg["material"]["baseline_total_density_g_cm3"])

    write_header = not out_csv.exists()
    with out_csv.open("a", newline="") as f:
        w = csv.writer(f)
        if write_header:
            w.writerow([
                "case_id","mode","u_mass_kg","density_g_cm3_requested","density_g_cm3_used",
                "keff","sd","keff_plus_2sd","pass_le_0p97","statepoint"
            ])

        # ---- MASS SWEEP ----
        for mkg in cfg["mass_sweep_kg"]:
            case_id = f"mass_{mkg:.3f}kg"
            run_dir = cases_dir / case_id
            run_dir.mkdir(parents=True, exist_ok=True)

            sp = latest_statepoint(run_dir)
            rho_used = ""
            if sp is None:
                model, rho_used = build_limiting_tank_model(cfg=cfg, u_mass_kg=float(mkg), density_g_cm3=base_rho)
                model.export_to_xml(directory=str(run_dir))
                openmc.run(cwd=str(run_dir), threads=threads)
                sp = latest_statepoint(run_dir)

            keff, sd, k2 = read_keff(sp)
            ok = (k2 <= float(cfg["acceptance_keff_plus_2sd"]))
            w.writerow([case_id,"mass",mkg,base_rho,rho_used,keff,sd,k2,ok,sp.name])
            f.flush()
            print(f"{case_id}: k+2sd={k2:.6f}  {'PASS' if ok else 'FAIL'}")

        # ---- CONCENTRATION SWEEP ----
        c = cfg.get("concentration_sweep", {})
        if c.get("enabled", False):
            mkg = float(c["u_mass_kg_fixed"])
            for mult in c["density_multipliers"]:
                rho = base_rho * float(mult)
                case_id = f"conc_mass{mkg:.3f}kg_rho{rho:.3f}"
                run_dir = cases_dir / case_id
                run_dir.mkdir(parents=True, exist_ok=True)

                sp = latest_statepoint(run_dir)
                rho_used = ""
                if sp is None:
                    model, rho_used = build_limiting_tank_model(cfg=cfg, u_mass_kg=mkg, density_g_cm3=rho)
                    model.export_to_xml(directory=str(run_dir))
                    openmc.run(cwd=str(run_dir), threads=threads)
                    sp = latest_statepoint(run_dir)

                keff, sd, k2 = read_keff(sp)
                ok = (k2 <= float(cfg["acceptance_keff_plus_2sd"]))
                w.writerow([case_id,"concentration",mkg,rho,rho_used,keff,sd,k2,ok,sp.name])
                f.flush()
                print(f"{case_id}: k+2sd={k2:.6f}  {'PASS' if ok else 'FAIL'}")

    print(f"Wrote: {out_csv}")

if __name__ == "__main__":
    main()
