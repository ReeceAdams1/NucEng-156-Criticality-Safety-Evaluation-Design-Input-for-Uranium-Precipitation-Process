from __future__ import annotations
import openmc
from flooding_materials import make_steel_sae304, make_water, make_u_plus_water_mixture

INCH_TO_CM = 2.54

def build_tank_with_reflector(*, cfg: dict, water_reflector_in: float) -> tuple[openmc.Model, float]:
    g = cfg["geometry"]
    s = cfg["baseline_solution"]
    r = cfg["run"]

    r_in = float(g["inner_diameter_cm"]) / 2.0
    h_cm = float(g["fill_height_cm"])
    wall_cm = float(g["wall_thickness_in"]) * INCH_TO_CM
    r_out = r_in + wall_cm

    refl_cm = float(water_reflector_in) * INCH_TO_CM

    # Materials
    T = float(s.get("temperature_K", 294.0))
    sol, rho_used = make_u_plus_water_mixture(
        name="U_solution",
        volume_L=float(s["volume_L_reference"]),
        u_mass_kg=float(s["u_mass_kg"]),
        enrichment_u235=float(s["enrichment_u235"]),
        total_density_g_cm3=float(s["total_density_g_cm3"]),
        temperature_K=T
    )
    steel = make_steel_sae304(8.0, T)
    water = make_water(0.997, T)
    mats = openmc.Materials([sol, steel, water])

    # Surfaces
    z_sol0 = openmc.ZPlane(z0=0.0)
    z_sol1 = openmc.ZPlane(z0=h_cm)

    cyl_sol  = openmc.ZCylinder(r=r_in)
    cyl_wall = openmc.ZCylinder(r=r_out)

    # If reflector is 0", make steel OD the vacuum boundary (no extra surfaces)
    if refl_cm <= 0.0:
        cyl_wall.boundary_type = "vacuum"
        z_sol0.boundary_type = "vacuum"
        z_sol1.boundary_type = "vacuum"

        sol_cell  = openmc.Cell(name="solution",   fill=sol,   region=-cyl_sol & +z_sol0 & -z_sol1)
        wall_cell = openmc.Cell(name="steel_wall", fill=steel, region=+cyl_sol & -cyl_wall & +z_sol0 & -z_sol1)

        geom = openmc.Geometry(openmc.Universe(cells=[sol_cell, wall_cell]))

    else:
        # Flooding water extends around AND above/below by the same reflector thickness
        z0 = openmc.ZPlane(z0=-refl_cm, boundary_type="vacuum")
        z1 = openmc.ZPlane(z0=h_cm + refl_cm, boundary_type="vacuum")
        cyl_refl = openmc.ZCylinder(r=r_out + refl_cm, boundary_type="vacuum")

        sol_cell  = openmc.Cell(name="solution",   fill=sol,   region=-cyl_sol & +z_sol0 & -z_sol1)
        wall_cell = openmc.Cell(name="steel_wall", fill=steel, region=+cyl_sol & -cyl_wall & +z_sol0 & -z_sol1)

        # Water is everything inside the reflector boundary, except the tank volume (inside steel OD) over 0..h
        inside_refl = -cyl_refl & +z0 & -z1
        tank_volume = -cyl_wall & +z_sol0 & -z_sol1
        water_region = inside_refl & ~tank_volume

        water_cell = openmc.Cell(name="flood_water", fill=water, region=water_region)
        geom = openmc.Geometry(openmc.Universe(cells=[sol_cell, wall_cell, water_cell]))

    # Settings
    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = int(r["particles"])
    settings.batches   = int(r["batches"])
    settings.inactive  = int(r["inactive"])

    ll = (-r_in, -r_in, 0.0)
    ur = (+r_in, +r_in, h_cm)
    settings.source = openmc.Source(space=openmc.stats.Box(ll, ur, only_fissionable=True))

    # Optional: turn this on only if you still see lost particles
    # settings.geometry_debug = True
    # settings.max_lost_particles = 1

    model = openmc.Model(geometry=geom, materials=mats, settings=settings)
    return model, rho_used
