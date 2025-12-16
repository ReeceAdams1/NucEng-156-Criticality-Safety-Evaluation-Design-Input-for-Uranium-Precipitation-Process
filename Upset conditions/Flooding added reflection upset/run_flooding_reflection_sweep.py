from __future__ import annotations
import csv, json, os
from pathlib import Path
import openmc

from flooding_model import build_tank_with_reflector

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
    cfg = json.loads((here / "flooding_config.json").read_text(encoding="utf-8"))

    cases_dir = here / "cases"
    results_dir = here / "results"
    cases_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    out_csv = results_dir / "flooding_added_reflection_results.csv"
    threads = int(os.environ.get("OMP_NUM_THREADS", "8"))
    limit = float(cfg["acceptance_keff_plus_2sd"])

    write_header = not out_csv.exists()
    with out_csv.open("a", newline="") as f:
        w = csv.writer(f)
        if write_header:
            w.writerow([
                "case_id","water_reflector_in",
                "u_mass_kg","volume_L","enrichment_u235","density_g_cm3_used",
                "keff","sd","keff_plus_2sd","pass_le_0p97","statepoint"
            ])

        for refl_in in cfg["reflector_sweep_water_in"]:
            case_id = f"refl_{float(refl_in):.3f}in"
            run_dir = cases_dir / case_id
            run_dir.mkdir(parents=True, exist_ok=True)

            sp = latest_statepoint(run_dir)
            rho_used = ""
            if sp is None:
                model, rho_used = build_tank_with_reflector(cfg=cfg, water_reflector_in=float(refl_in))
                model.export_to_xml(directory=str(run_dir))
                openmc.run(cwd=str(run_dir), threads=threads)
                sp = latest_statepoint(run_dir)

            keff, sd, k2 = read_keff(sp)
            ok = (k2 <= limit)

            s = cfg["baseline_solution"]
            w.writerow([
                case_id, refl_in,
                s["u_mass_kg"], s["volume_L_reference"], s["enrichment_u235"], rho_used,
                keff, sd, k2, ok, sp.name
            ])
            f.flush()

            print(f"{case_id}: k+2sd={k2:.6f}  {'PASS' if ok else 'FAIL'}")

    print(f"Wrote: {out_csv}")

if __name__ == "__main__":
    main()
