# b1_model.py
from __future__ import annotations

import openmc
from b1_materials import make_materials


def build_model(*, case: dict) -> openmc.Model:
    """
    Builds an OpenMC model for one geometry-distortion upset case.

    Distortions implemented:
      - pitch_scale < 1.0 moves tanks closer together (reduced spacing)
      - radius_scale > 1.0 bulges inner solution radius (more reactive)
      - conserve_volume=True adjusts fill height to keep solution volume constant

    NOTE: b1_materials.py still contains placeholder materials.
          Replace with your real solution/wall/outside materials.
    """
    mats = make_materials()
    solution = mats[0]
    wall = mats[1]
    outside = mats[2]

    array_n = int(case.get("array_n", 2))
    pitch_cm = float(case.get("pitch_cm", 50.0))
    pitch_scale = float(case.get("pitch_scale", 1.0))
    inner_diam_cm = float(case.get("inner_diameter_cm", 20.0))
    outer_diam_cm = float(case.get("outer_diameter_cm", 20.6))
    fill_h_cm = float(case.get("fill_height_cm", 28.6478897565))
    radius_scale = float(case.get("radius_scale", 1.0))
    conserve_volume = bool(case.get("conserve_volume", True))
    boundary = str(case.get("boundary", "vacuum")).lower()

    pitch_eff = pitch_cm * pitch_scale

    r_in_base = inner_diam_cm / 2.0
    r_out = outer_diam_cm / 2.0
    r_in = r_in_base * radius_scale

    if r_in >= r_out:
        raise ValueError(
            f"Invalid case {case.get('case_id','(no id)')}: "
            f"inner radius {r_in:.4f} >= outer radius {r_out:.4f}"
        )

    # Keep solution volume constant if requested
    if conserve_volume:
        fill_h_eff = fill_h_cm * (r_in_base ** 2) / (r_in ** 2)
    else:
        fill_h_eff = fill_h_cm

    # --- Single tank surfaces ---
    cyl_in = openmc.ZCylinder(r=r_in)
    cyl_out = openmc.ZCylinder(r=r_out)
    z0 = openmc.ZPlane(z0=0.0)
    z1 = openmc.ZPlane(z0=fill_h_eff)

    sol_region = -cyl_in & +z0 & -z1
    wall_region = +cyl_in & -cyl_out & +z0 & -z1

    sol_cell = openmc.Cell(name="solution", fill=solution, region=sol_region)
    wall_cell = openmc.Cell(name="tank_wall", fill=wall, region=wall_region)

    # --- Unit cell boundary (square prism) ---
    half_pitch = pitch_eff / 2.0
    x_min = openmc.XPlane(x0=-half_pitch)
    x_max = openmc.XPlane(x0=+half_pitch)
    y_min = openmc.YPlane(y0=-half_pitch)
    y_max = openmc.YPlane(y0=+half_pitch)

    if boundary == "reflective":
        for s in (x_min, x_max, y_min, y_max):
            s.boundary_type = "reflective"
    else:
        for s in (x_min, x_max, y_min, y_max):
            s.boundary_type = "vacuum"

    outside_region = (+x_min & -x_max & +y_min & -y_max & +z0 & -z1 & ~(-cyl_out))
    outside_cell = openmc.Cell(name="outside_medium", fill=outside, region=outside_region)

    unit_univ = openmc.Universe(cells=[sol_cell, wall_cell, outside_cell])

    # --- Lattice array ---
    lat = openmc.RectLattice(name="tank_array")
    lat.pitch = (pitch_eff, pitch_eff)
    lat.lower_left = (-array_n * pitch_eff / 2.0, -array_n * pitch_eff / 2.0)
    lat.universes = [[unit_univ for _ in range(array_n)] for _ in range(array_n)]

    # Root region around the lattice
    X0 = openmc.XPlane(x0=-array_n * pitch_eff / 2.0, boundary_type="vacuum")
    X1 = openmc.XPlane(x0=+array_n * pitch_eff / 2.0, boundary_type="vacuum")
    Y0 = openmc.YPlane(y0=-array_n * pitch_eff / 2.0, boundary_type="vacuum")
    Y1 = openmc.YPlane(y0=+array_n * pitch_eff / 2.0, boundary_type="vacuum")
    Z0 = openmc.ZPlane(z0=0.0, boundary_type="vacuum")
    Z1 = openmc.ZPlane(z0=fill_h_eff, boundary_type="vacuum")

    root_region = +X0 & -X1 & +Y0 & -Y1 & +Z0 & -Z1
    root_cell = openmc.Cell(name="root_lattice_cell", fill=lat, region=root_region)

    geom = openmc.Geometry(openmc.Universe(cells=[root_cell]))

    # --- Settings (keep in sync with your typical runs if you want) ---
    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = int(case.get("particles", 20000))
    settings.batches = int(case.get("batches", 200))
    settings.inactive = int(case.get("inactive", 50))

    ll = (-array_n * pitch_eff / 2.0, -array_n * pitch_eff / 2.0, 0.0)
    ur = (+array_n * pitch_eff / 2.0, +array_n * pitch_eff / 2.0, fill_h_eff)
    settings.source = openmc.Source(space=openmc.stats.Box(ll, ur, only_fissionable=True))

    model = openmc.Model(geometry=geom, materials=mats, settings=settings)
    return model
