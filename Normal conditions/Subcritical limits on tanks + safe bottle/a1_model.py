import math
import openmc
from a1_materials import make_water, make_steel, make_u_solution_as_u_plus_water

def build_cylindrical_tank_model(
    *,
    case_name: str,
    inner_diameter_cm: float,
    volume_liters: float,
    u_mass_kg: float,
    enrichment_u235: float,
    mixture_density_g_cm3: float,
    steel_wall_thickness_cm: float,
    steel_endcap_thickness_cm: float,
    reflector_thickness_cm: float,
    settings: dict,
    max_length_cm: float | None = None) -> openmc.Model:
    """
    Cylinder of solution with computed height to preserve volume.
    SS wall + SS endcaps, surrounded by 1" water reflector (all sides), vacuum outside.
    """

    # Geometry dimensions
    r_in = inner_diameter_cm / 2.0
    vol_cm3 = volume_liters * 1000.0
    h_in = vol_cm3 / (math.pi * r_in * r_in)
    if max_length_cm is not None and h_in > max_length_cm:
        raise ValueError(
            f"Fill height {h_in:.2f} cm exceeds container length {max_length_cm:.2f} cm "
            f"(ID={inner_diameter_cm:.2f} cm, V={volume_liters} L)"
        )


    r_steel = r_in + steel_wall_thickness_cm
    r_water = r_steel + reflector_thickness_cm

    z0 = 0.0
    z1 = h_in
    z0_steel = z0 - steel_endcap_thickness_cm
    z1_steel = z1 + steel_endcap_thickness_cm
    z0_water = z0_steel - reflector_thickness_cm
    z1_water = z1_steel + reflector_thickness_cm

    # Surfaces
    cyl_in = openmc.ZCylinder(r=r_in)
    cyl_steel = openmc.ZCylinder(r=r_steel)
    cyl_water = openmc.ZCylinder(r=r_water)

    z_bot = openmc.ZPlane(z0)
    z_top = openmc.ZPlane(z1)
    z_bot_steel = openmc.ZPlane(z0_steel)
    z_top_steel = openmc.ZPlane(z1_steel)
    z_bot_water = openmc.ZPlane(z0_water)
    z_top_water = openmc.ZPlane(z1_water)

    # Outer boundary (simple vacuum box around everything)
    pad = 2.0  # cm extra beyond reflector cylinder
    x_min = openmc.XPlane(x0=-(r_water + pad), boundary_type="vacuum")
    x_max = openmc.XPlane(x0=+(r_water + pad), boundary_type="vacuum")
    y_min = openmc.YPlane(y0=-(r_water + pad), boundary_type="vacuum")
    y_max = openmc.YPlane(y0=+(r_water + pad), boundary_type="vacuum")

    # Regions
    solution_region = (-cyl_in) & (+z_bot) & (-z_top)

    # Steel side wall: between cyl_in and cyl_steel, over solution height
    steel_wall_region = (+cyl_in) & (-cyl_steel) & (+z_bot) & (-z_top)

    # Steel endcaps: bottom + top disks inside cyl_steel
    steel_bot_region = (-cyl_steel) & (+z_bot_steel) & (-z_bot)
    steel_top_region = (-cyl_steel) & (+z_top) & (-z_top_steel)

    # Water reflector: cylindrical shell + water above/below, all inside cyl_water and between water z planes
    water_region = (-cyl_water) & (+z_bot_water) & (-z_top_water) & (
        (+cyl_steel) | (-z_bot_steel) | (+z_top_steel)
    )

    # Outside void: everything inside vacuum box not already filled
    outside_region = (+x_min) & (-x_max) & (+y_min) & (-y_max) & (
        (+cyl_water) | (-z_bot_water) | (+z_top_water)
    )

    # Materials
    water = make_water(temperature_K=294.0)
    steel = make_steel(temperature_K=294.0)


    solution = make_u_solution_as_u_plus_water(
        name=f"{case_name}_solution",
        volume_liters=volume_liters,
        u_mass_kg=u_mass_kg,
        enrichment_u235=enrichment_u235,
        total_density_g_cm3=mixture_density_g_cm3
    )

    # Cells
    c_solution = openmc.Cell(name="solution", region=solution_region, fill=solution)
    c_steel_wall = openmc.Cell(name="steel_wall", region=steel_wall_region, fill=steel)
    c_steel_bot = openmc.Cell(name="steel_bottom", region=steel_bot_region, fill=steel)
    c_steel_top = openmc.Cell(name="steel_top", region=steel_top_region, fill=steel)
    c_water = openmc.Cell(name="water_reflector", region=water_region, fill=water)
    c_outside = openmc.Cell(name="outside_void", region=outside_region)

    root = openmc.Universe(cells=[c_solution, c_steel_wall, c_steel_bot, c_steel_top, c_water, c_outside])
    geom = openmc.Geometry(root)

    mats = openmc.Materials([solution, steel, water])

    # Settings
    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.batches = int(settings["batches"])
    s.inactive = int(settings["inactive"])
    s.particles = int(settings["particles"])

    # Source in solution region
    bbox = ((-(r_in*0.9), -(r_in*0.9), z0 + 0.05*h_in), (+(r_in*0.9), +(r_in*0.9), z1 - 0.05*h_in))
    s.source = openmc.IndependentSource(space=openmc.stats.Box(bbox[0], bbox[1], only_fissionable=True))

    # Threads can be controlled at runtime via OMP_NUM_THREADS
    model = openmc.Model(geometry=geom, materials=mats, settings=s)
    return model, h_in
