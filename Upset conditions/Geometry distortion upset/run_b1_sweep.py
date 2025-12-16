"""B1 geometry distortion upset sweep runner.

Expected behavior (match your A2 style):
- Read b1_config.json
- For each case:
  - Create per-case folder under cases/<case_id>/
  - Export XML there
  - Run OpenMC there
  - Write results row to results/b1_results.csv
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import openmc

from b1_model import build_model


def latest_statepoint(run_dir: Path) -> Path | None:
    sps = sorted(run_dir.glob("statepoint.*.h5"))
    return sps[-1] if sps else None


def read_keff(sp_path: Path):
    with openmc.StatePoint(str(sp_path)) as sp:
        k = sp.k_combined
        keff = float(k.nominal_value)
        sd = float(k.std_dev)
    return keff, sd, keff + 2.0 * sd


def main():
    here = Path(__file__).resolve().parent
    cfg_path = here / "b1_config.json"
    cases_dir = here / "cases"
    results_dir = here / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    cases_dir.mkdir(parents=True, exist_ok=True)

    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    out_csv = results_dir / "b1_geometry_distortion_results.csv"

    threads = int(os.environ.get("OMP_NUM_THREADS", "8"))

    write_header = not out_csv.exists()
    with out_csv.open("a", newline="") as f:
        w = csv.writer(f)
        if write_header:
            w.writerow(["case_id", "keff", "sd", "keff_plus_2sd", "statepoint_file"])

        for case in cfg["cases"]:
            case_id = case["case_id"]
            run_dir = cases_dir / case_id
            run_dir.mkdir(parents=True, exist_ok=True)

            sp = latest_statepoint(run_dir)
            if sp is None:
                # Build model and export inputs
                model = build_model(case=case)
                model.export_to_xml(directory=str(run_dir))

                # Run OpenMC in that folder
                openmc.run(cwd=str(run_dir), threads=threads)

                sp = latest_statepoint(run_dir)

            if sp is None:
                raise RuntimeError(f"No statepoint found for {case_id} in {run_dir}")

            keff, sd, k2 = read_keff(sp)
            print(f"{case_id}: keff={keff:.6f} sd={sd:.6f} k+2sd={k2:.6f}")
            w.writerow([case_id, keff, sd, k2, sp.name])
            f.flush()

    print(f"Wrote results: {out_csv}")


if __name__ == "__main__":
    main()
