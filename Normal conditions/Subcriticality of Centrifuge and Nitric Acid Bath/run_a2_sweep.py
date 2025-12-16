import argparse
import csv
import json
import pathlib

import openmc
from a2_model import build_centrifuge_model, build_nitric_bath_model

INCH = 2.54

def run_one(case_dir: pathlib.Path, model: openmc.Model, threads: int):
    case_dir.mkdir(parents=True, exist_ok=True)
    model.export_to_xml(directory=str(case_dir))

    if threads and threads > 0:
        openmc.run(cwd=str(case_dir), threads=int(threads), output=True)
    else:
        openmc.run(cwd=str(case_dir), output=True)

    sps = sorted(case_dir.glob("statepoint.*.h5"))
    if not sps:
        raise RuntimeError(f"No statepoint found in {case_dir}")
    sp = sps[-1]

    with openmc.StatePoint(str(sp)) as st:
        k = st.k_combined
        return float(k.n), float(k.s), sp.name

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="a2_config.json")
    ap.add_argument("--out", default="results/a2_keff.csv")
    args = ap.parse_args()

    base = pathlib.Path(__file__).resolve().parent
    cfg = json.loads((base / args.config).read_text())

    out_csv = base / args.out
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    cases_dir = base / "cases"
    cases_dir.mkdir(exist_ok=True)

    # Common
    refl_in = float(cfg["reflector_thickness_in"])
    steel_rho = float(cfg["steel_density_g_cm3"])
    endcap_in = float(cfg["steel_endcap_thickness_in"])
    tol_in = float(cfg["tolerance_in"])
    apply_tol = bool(cfg["apply_conservative_tolerance"])

    u_batch = float(cfg["u_mass_batch_kg"])
    v_batch = float(cfg["volume_batch_L"])
    enr = float(cfg["enrichment_u235"])
    sol_rho = float(cfg["solution_total_density_g_cm3"])

    settings = cfg["settings"]
    threads = int(settings.get("threads", 0))

    rows = []
    header = [
        "system", "case", "u_mass_kg", "notes",
        "keff", "sd", "keff_plus_2sd", "statepoint"
    ]

    # ----------------- Centrifuge -----------------
    c = cfg["centrifuge"]
    L_in = float(c["length_in"])
    OD_in = float(c["outer_diameter_in"])
    bowlD_in = float(c["bowl_diameter_in"])
    coreD_in = float(c["core_diameter_in"])
    fin_t_in = float(c["fin_thickness_in"])
    n_fins = int(c["num_fins"])

    # Conservative tolerance: increase bowl, decrease core, decrease outer, decrease fin thickness
    if apply_tol:
        bowlD_eff = bowlD_in + tol_in
        coreD_eff = max(0.05, coreD_in - tol_in)
        OD_eff    = max(bowlD_eff + 0.1, OD_in - tol_in)
        fin_t_eff = max(0.01, fin_t_in - tol_in)
    else:
        bowlD_eff, coreD_eff, OD_eff, fin_t_eff = bowlD_in, coreD_in, OD_in, fin_t_in

    for case in c["cases"]:
        name = case["name"]
        mode = case["fill_mode"]

        if mode == "scaled_from_batch_concentration":
            # Scale U mass by volume ratio: (bowl volume)/(batch volume) * u_batch
            # Use bowl cylinder volume as the "fill volume" (conservative).
            r_bowl_cm = 0.5 * bowlD_eff * INCH
            L_cm = L_in * INCH
            bowl_vol_L = (3.1415926535 * r_bowl_cm * r_bowl_cm * L_cm) / 1000.0
            u_mass = u_batch * (bowl_vol_L / v_batch)
            notes = f"scaled from 2.7kg/9L; bowl_vol_L={bowl_vol_L:.3f}"
        elif mode == "override_u_mass":
            u_mass = float(case["u_mass_override_kg"])
            notes = "override U mass in bowl"
        else:
            raise ValueError(f"Unknown fill_mode: {mode}")

        model, meta = build_centrifuge_model(
            name=name,
            length_in=L_in,
            outer_diam_in=OD_eff,
            bowl_diam_in=bowlD_eff,
            core_diam_in=coreD_eff,
            fin_thickness_in=fin_t_eff,
            num_fins=n_fins,
            reflector_in=refl_in,
            endcap_thickness_in=endcap_in,
            steel_density=steel_rho,
            u_mass_kg=u_mass,
            enrichment_u235=enr,
            solution_density_g_cm3=sol_rho,
            settings=settings
        )

        case_dir = cases_dir / f"centrifuge__{name}"
        k, sd, sp = run_one(case_dir, model, threads=threads)
        rows.append(["centrifuge", name, u_mass, notes, k, sd, k + 2*sd, sp])

    # ----------------- Nitric acid bath -----------------
    b = cfg["nitric_bath"]
    innerL = float(b["inner_length_in"])
    innerW = float(b["inner_width_in"])
    innerH = float(b["inner_depth_in"])
    wall   = float(b["wall_thickness_in"])
    spillV = float(b["spill_volume_L"])

    for u_mass in b["u_mass_sweep_kg"]:
        u_mass = float(u_mass)
        name = f"bath_u{u_mass:.3f}kg"
        model, meta = build_nitric_bath_model(
            name=name,
            inner_L_in=innerL,
            inner_W_in=innerW,
            inner_H_in=innerH,
            wall_in=wall,
            reflector_in=refl_in,
            steel_density=steel_rho,
            spill_volume_L=spillV,
            u_mass_kg=u_mass,
            enrichment_u235=enr,
            solution_density_g_cm3=sol_rho,
            settings=settings
        )
        case_dir = cases_dir / f"bath__u{u_mass:.3f}kg"
        k, sd, sp = run_one(case_dir, model, threads=threads)
        notes = f"spillV_L={spillV}, spill_h_cm={meta['spill_height_cm']:.2f}"
        rows.append(["nitric_bath", name, u_mass, notes, k, sd, k + 2*sd, sp])

    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)

    worst = max(rows, key=lambda r: r[6])  # keff+2sd
    print(f"Wrote: {out_csv}")
    print(f"Worst case: system={worst[0]} case={worst[1]} u_mass_kg={worst[2]} keff+2sd={worst[6]:.6f}")

if __name__ == "__main__":
    main()
