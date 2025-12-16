import csv
import json
import pathlib
import openmc

from a3_model import build_cylindrical_unitcell

def run_one(case_dir: pathlib.Path, model: openmc.Model, threads: int):
    case_dir.mkdir(parents=True, exist_ok=True)
    model.export_to_xml(directory=str(case_dir))
    openmc.run(cwd=str(case_dir), threads=int(threads), output=True)

    sps = sorted(case_dir.glob("statepoint.*.h5"))
    if not sps:
        raise RuntimeError(f"No statepoint found in {case_dir}")
    sp = sps[-1]
    with openmc.StatePoint(str(sp)) as st:
        k = st.k_combined
        return float(k.n), float(k.s), sp.name

def main():
    base = pathlib.Path(__file__).resolve().parent
    cfg = json.loads((base / "a3_config.json").read_text())

    results_dir = base / "results"
    cases_dir = base / "cases"
    results_dir.mkdir(exist_ok=True)
    cases_dir.mkdir(exist_ok=True)

    out_csv = results_dir / "a3_spacing.csv"
    threads = int(cfg["settings"]["threads"])

    common = dict(
        reflector_water_in=float(cfg["reflector_water_in"]),
        ground_water_in=float(cfg["ground_water_in"]),
        volume_L=float(cfg["volume_L"]),
        u_mass_kg=float(cfg["u_mass_kg"]),
        enrichment_u235=float(cfg["enrichment_u235"]),
        solution_density_g_cm3=float(cfg["solution_total_density_g_cm3"]),
        steel_density_g_cm3=float(cfg["steel_density_g_cm3"]),
        settings=cfg["settings"]
    )

    rows = []
    header = [
        "group", "unit_name", "pitch_cm", "edge_to_edge_cm",
        "inner_diameter_cm", "outer_diameter_cm", "fill_height_cm",
        "keff", "sd", "keff_plus_2sd", "statepoint"
    ]

    def sweep(unit_cfg, group_name):
        name = unit_cfg["name"]
        inner_d = float(unit_cfg["inner_diameter_cm"])
        steel_wall_in = float(unit_cfg["steel_wall_in"])
        for pitch in unit_cfg["pitch_cm_list"]:
            pitch = float(pitch)
            model, meta = build_cylindrical_unitcell(
                name=f"{group_name}_{name}_p{pitch:g}",
                pitch_cm=pitch,
                inner_diameter_cm=inner_d,
                steel_wall_in=steel_wall_in,
                **common
            )
            outer_d = float(meta["outer_diameter_cm"])
            edge = pitch - outer_d
            case_dir = cases_dir / f"{group_name}__{name}__pitch_{pitch:g}cm"
            k, sd, sp = run_one(case_dir, model, threads=threads)
            rows.append([
                group_name, name, pitch, edge,
                inner_d, outer_d, meta["height_cm"],
                k, sd, k + 2*sd, sp
            ])

    sweep(cfg["equipment_unit"], "equipment_array")
    sweep(cfg["safe_bottle_unit"], "safe_bottle_array")

    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)

    worst = max(rows, key=lambda r: r[9])
    print(f"Wrote: {out_csv}")
    print(f"Worst case: group={worst[0]} unit={worst[1]} pitch_cm={worst[2]} keff+2sd={worst[9]:.6f}")

if __name__ == "__main__":
    main()
