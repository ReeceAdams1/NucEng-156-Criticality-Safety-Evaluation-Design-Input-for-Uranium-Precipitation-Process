from __future__ import annotations
import csv, json, os
from pathlib import Path
import openmc
from b1_centrifuge_model import build_model

def latest_statepoint(run_dir: Path):
    sps = sorted(run_dir.glob("statepoint.*.h5"))
    return sps[-1] if sps else None

def read_keff(sp_path: Path):
    with openmc.StatePoint(str(sp_path)) as sp:
        k = sp.k_combined
        return float(k.nominal_value), float(k.std_dev)

def main():
    here = Path(__file__).resolve().parent
    cfg = json.loads((here / "b1_centrifuge_config.json").read_text(encoding="utf-8"))

    cases_dir = here / "cases"
    results_dir = here / "results"
    cases_dir.mkdir(exist_ok=True)
    results_dir.mkdir(exist_ok=True)

    out_csv = results_dir / "b1_centrifuge_geom_distortion_results.csv"
    threads = int(os.environ.get("OMP_NUM_THREADS", "8"))

    write_header = not out_csv.exists()
    with out_csv.open("a", newline="") as f:
        w = csv.writer(f)
        if write_header:
            w.writerow(["case_id","length_in","housing_od_in","bowl_id_in","core_od_in","u_mass_kg","keff","sd","keff_plus_2sd","statepoint"])

        for case in cfg["cases"]:
            case_id = case["case_id"]
            run_dir = cases_dir / case_id
            run_dir.mkdir(parents=True, exist_ok=True)

            sp = latest_statepoint(run_dir)
            if sp is None:
                model = build_model(case)
                model.export_to_xml(directory=str(run_dir))
                openmc.run(cwd=str(run_dir), threads=threads)
                sp = latest_statepoint(run_dir)

            if sp is None:
                raise RuntimeError(f"No statepoint found for {case_id}")

            keff, sd = read_keff(sp)
            k2 = keff + 2.0*sd
            print(f"{case_id}: keff={keff:.6f} sd={sd:.6f} k+2sd={k2:.6f}")

            w.writerow([case_id, case["length_in"], case["housing_od_in"], case["bowl_id_in"], case["core_od_in"], case["u_mass_kg"],
                        keff, sd, k2, sp.name])
            f.flush()

    print(f"Wrote: {out_csv}")

if __name__ == "__main__":
    main()
