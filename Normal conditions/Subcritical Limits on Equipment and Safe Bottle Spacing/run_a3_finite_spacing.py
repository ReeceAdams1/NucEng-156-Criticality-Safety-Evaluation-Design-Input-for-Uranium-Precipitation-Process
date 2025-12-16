import csv
import json
import pathlib
import openmc

from a3_finite_model import build_finite_array_model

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
    cfg = json.loads((base / "a3_finite_config.json").read_text())

    cases_dir = base / "cases"
    results_dir = base / "results"
    cases_dir.mkdir(exist_ok=True)
    results_dir.mkdir(exist_ok=True)

    out_csv = results_dir / "a3_finite_spacing.csv"
    threads = int(cfg["settings"]["threads"])

    common = dict(
        ground_water_in=float(cfg["ground_water_in"]),
        room_padding_cm=float(cfg["room_padding_cm"]),
        volume_L=float(cfg["volume_L"]),
        u_mass_kg=float(cfg["u_mass_kg"]),
        enrichment_u235=float(cfg["enrichment_u235"]),
        solution_density_g_cm3=float(cfg["solution_total_density_g_cm3"]),
        steel_density_g_cm3=float(cfg["steel_density_g_cm3"]),
        settings=cfg["settings"]
    )

    header = [
        "group", "unit_name", "array_n",
        "pitch_cm", "edge_to_edge_cm",
        "inner_diameter_cm", "outer_diameter_cm", "fill_height_cm",
        "keff", "sd", "keff_plus_2sd", "statepoint"
    ]
    rows = []

    def sweep(group, unit):
        name = unit["name"]
        inner_d = float(unit["inner_diameter_cm"])
        wall_cm = float(unit["steel_wall_cm"])
        for n in cfg["array_sizes"]:
            n = int(n)
            for pitch in unit["pitch_cm_list"]:
                pitch = float(pitch)
                case_name = f"{group}__{name}__n{n}__p{pitch:g}"
                model, meta = build_finite_array_model(
                    case_name=case_name,
                    n=n,
                    pitch_cm=pitch,
                    inner_diameter_cm=inner_d,
                    steel_wall_cm=wall_cm,
                    **common
                )
                case_dir = cases_dir / case_name
                k, sd, sp = run_one(case_dir, model, threads=threads)
                rows.append([
                    group, name, n,
                    pitch, meta["edge_to_edge_cm"],
                    inner_d, meta["outer_diameter_cm"], meta["fill_height_cm"],
                    k, sd, k + 2*sd, sp
                ])

    sweep("equipment_finite_array", cfg["equipment_unit"])
    sweep("safe_bottle_finite_array", cfg["safe_bottle_unit"])

    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)

    worst = max(rows, key=lambda r: r[10])
    print(f"Wrote: {out_csv}")
    print(f"Worst case: group={worst[0]} unit={worst[1]} n={worst[2]} pitch={worst[3]} keff+2sd={worst[10]:.6f}")

if __name__ == "__main__":
    main()
