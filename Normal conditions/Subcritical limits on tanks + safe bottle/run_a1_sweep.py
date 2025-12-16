import argparse
import csv
import json
import os
import pathlib
import shutil

import openmc
from a1_model import build_cylindrical_tank_model

def run_one_case(case_dir: pathlib.Path, model: openmc.Model, threads: int):
    case_dir.mkdir(parents=True, exist_ok=True)

    # Write XMLs into case directory
    model.export_to_xml(directory=str(case_dir))

    # Run OpenMC in that directory
    # (Older OpenMC Python API does not accept env=...)
    if threads and threads > 0:
        openmc.run(cwd=str(case_dir), threads=int(threads), output=True)
    else:
        openmc.run(cwd=str(case_dir), output=True)

    # Grab latest statepoint
    sps = sorted(case_dir.glob("statepoint.*.h5"))
    if not sps:
        raise RuntimeError(f"No statepoint found in {case_dir}")
    sp_path = sps[-1]

    with openmc.StatePoint(str(sp_path)) as sp:
        k = sp.k_combined
        return float(k.n), float(k.s), sp_path.name

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="a1_config.json")
    ap.add_argument("--out", default="results/a1_keff.csv")
    ap.add_argument("--keep-xml", action="store_true", help="Keep generated case XMLs (default keeps anyway).")
    args = ap.parse_args()

    base = pathlib.Path(__file__).resolve().parent
    cfg_path = base / args.config
    cfg = json.loads(cfg_path.read_text())

    out_csv = base / args.out
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    cases_dir = base / "cases"
    cases_dir.mkdir(exist_ok=True)

    vol_L = float(cfg["volume_liters"])
    u_mass_kg = float(cfg["u_mass_kg"])
    enr = float(cfg["enrichment_u235"])

    refl = float(cfg["reflector_thickness_cm"])
    wall = float(cfg["steel_wall_thickness_cm"])
    cap = float(cfg["steel_endcap_thickness_cm"])

    settings = cfg["settings"]
    threads = int(settings.get("threads", 0))

    rows = []
    header = [
        "group", "solution", "inner_diameter_cm", "computed_height_cm",
        "volume_L", "u_mass_kg", "enrichment_u235",
        "mixture_density_g_cm3",
        "keff", "sd", "keff_plus_2sd",
        "statepoint"
    ]

    # ------------- TANK SWEEP -------------
    for sol in cfg["solutions"]:
        sol_name = sol["name"]
        rho = float(sol["mixture_total_density_g_cm3"])

        for D in cfg["tank_diameters_cm"]:
            D = float(D)
            group = "tank_diameter_sweep"
            case_name = f"{group}__{sol_name}__D{D:.2f}cm"
            case_dir = cases_dir / case_name

            model, h_cm = build_cylindrical_tank_model(
                case_name=case_name,
                inner_diameter_cm=D,
                volume_liters=vol_L,
                u_mass_kg=u_mass_kg,
                enrichment_u235=enr,
                mixture_density_g_cm3=rho,
                steel_wall_thickness_cm=wall,
                steel_endcap_thickness_cm=cap,
                reflector_thickness_cm=refl,
                settings=settings
            )

            k, sd, spname = run_one_case(case_dir, model, threads=threads)
            rows.append([
                group, sol_name, D, h_cm,
                vol_L, u_mass_kg, enr,
                rho,
                k, sd, k + 2.0*sd,
                spname
            ])

    # ------------- SAFE BOTTLE (FROM OD/ID + TOLERANCE) -------------
    sb = cfg["safe_bottle"]
    tol_in = float(sb.get("tolerance_in", 0.0))

    # Conservative: largest ID (ID + tol), smallest OD (OD - tol)
    id_in = float(sb["inner_diameter_in"]) + tol_in
    od_in = float(sb["outer_diameter_in"]) - tol_in
    length_in = float(sb["length_in"]) - tol_in  # conservative for length check

    if od_in <= id_in:
        raise ValueError(f"Invalid OD/ID after tolerance: OD={od_in} in, ID={id_in} in")

    wall_in = 0.5 * (od_in - id_in)

    D_sb_cm = id_in * 2.54
    wall_sb_cm = wall_in * 2.54
    max_len_cm = length_in * 2.54

    for sol in cfg["solutions"]:
        sol_name = sol["name"]
        rho = float(sol["mixture_total_density_g_cm3"])

        group = "safe_bottle_fixed"
        case_name = f"{group}__{sol_name}__ID{D_sb_cm:.2f}cm"
        case_dir = cases_dir / case_name

        model, h_cm = build_cylindrical_tank_model(
            case_name=case_name,
            inner_diameter_cm=D_sb_cm,
            volume_liters=vol_L,
            u_mass_kg=u_mass_kg,
            enrichment_u235=enr,
            mixture_density_g_cm3=rho,
            steel_wall_thickness_cm=wall_sb_cm,
            steel_endcap_thickness_cm=cap,
            reflector_thickness_cm=refl,
            settings=settings
        )

        k, sd, spname = run_one_case(case_dir, model, threads=threads)
        rows.append([
            group, sol_name, D_sb_cm, h_cm,
            vol_L, u_mass_kg, enr,
            rho,
            k, sd, k + 2.0*sd,
            spname
        ])

    # Write CSV
    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)

    print(f"\nWrote: {out_csv}")
    # Quick screen summary
    worst = max(rows, key=lambda r: r[10])  # keff+2sd
    print(f"Worst case by keff+2sd: group={worst[0]} sol={worst[1]} D={worst[2]:.2f}cm keff+2sd={worst[10]:.6f}")

if __name__ == "__main__":
    main()
