from __future__ import annotations
import math
import openmc

from overmass_materials import make_steel_sae304, make_water, make_u_plus_water_mixture

INCH_TO_CM = 2.54

def build_limiting_tank_model(*, cfg: dict, u_mass_kg: float, density_g_cm3: float) -> tuple[openmc.Model, float]:
    g = cfg["limiting_vessel"]
    mcfg = cfg["material"]
    rcfg = cfg["run"]

    # --- Report-based geometry ---
    inner_diam_cm = float(g["inner_diameter_cm"])      # 20 cm
    h_cm          = float(g["fill_height_cm"])         # 28.65 cm
    wall_cm       = float(g["wall_thickness_in"]) * INCH_TO_CM      # 1"
    refl_cm       = float(g["water_reflector_in"]) * INCH_TO_CM     # 1"
    boundary      = str(g.get("boundary","vacuum")).lower()

    r_in  = inner_diam_cm / 2.0
    r_out = r_in + wall_cm

    # 9 L reference volume from report (use this for mixture volume)
    volume_L = float(g.get("volume_L_reference", 9.0))

    # --- Materials from report assumptions ---
    T = float(mcfg.get("temperature_K", 294.0))
    enr = float(mcfg.get("enrichment_u235", 0.90))

    solution, rho_used = make_u_plus_water_mixture(
        name="U_solution",
        volume_L=volume_L,
        u_mass_kg=float(u_mass_kg),
        enrichment_u235=enr,
        total_density_g_cm3=float(density_g_cm3),
        temperature_K=T
    )
    steel = make_steel_sae304(8.0, T)
    water = make_water(0.997, T)

    mats = openmc.Materials([solution, steel, water])

    # --- Surfaces ---
    # Extend water reflector above/below by 1" (conservative "full reflection" style)
    z0 = openmc.ZPlane(z0=-refl_cm, boundary_type="vacuum")
    z1 = openmc.ZPlane(z0=h_cm + refl_cm, boundary_type="vacuum")

    cyl_sol  = openmc.ZCylinder(r=r_in)
    cyl_wall = openmc.ZCylinder(r=r_out)
    cyl_refl = openmc.ZCylinder(r=r_out + refl_cm, boundary_type="vacuum")

    if boundary == "reflective":
        # Optional switch if you ever want reflective boundaries
        z0.boundary_type = "reflective"
        z1.boundary_type = "reflective"
        cyl_refl.boundary_type = "reflective"

    # Solution occupies 0..h_cm (no air pockets assumption → you can keep this)
    z_sol0 = openmc.ZPlane(z0=0.0)
    z_sol1 = openmc.ZPlane(z0=h_cm)

    sol_cell  = openmc.Cell(name="solution", fill=solution, region=-cyl_sol & +z_sol0 & -z_sol1)
    wall_cell = openmc.Cell(name="steel_wall", fill=steel, region=+cyl_sol & -cyl_wall & +z_sol0 & -z_sol1)

    # Water reflector shell (around and above/below)
    inside_refl = -cyl_refl & +z0 & -z1
    tank_solid  = (-cyl_wall & +z_sol0 & -z_sol1)  # everything inside steel OD over solution height
    refl_region = inside_refl & ~tank_solid
    refl_cell   = openmc.Cell(name="water_reflector", fill=water, region=refl_region)

    geom = openmc.Geometry(openmc.Universe(cells=[sol_cell, wall_cell, refl_cell]))

    # --- Settings ---
    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = int(rcfg["particles"])
    settings.batches   = int(rcfg["batches"])
    settings.inactive  = int(rcfg["inactive"])

    # Source only in fissionable region (prevents "no fission sites banked")
    ll = (-r_in, -r_in, 0.0)
    ur = (+r_in, +r_in, h_cm)
    settings.source = openmc.Source(space=openmc.stats.Box(ll, ur, only_fissionable=True))

    model = openmc.Model(geometry=geom, materials=mats, settings=settings)
    return model, rho_used
