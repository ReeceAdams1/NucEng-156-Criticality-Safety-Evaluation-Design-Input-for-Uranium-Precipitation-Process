import math
import openmc
from a3_materials import make_water, make_steel_sae304, make_u_plus_water_mixture

INCH = 2.54

def _src_box(lo, hi):
    # Compatible across OpenMC versions (only_fissionable deprecated in newer versions)
    try:
        return openmc.IndependentSource(space=openmc.stats.Box(lo, hi, constraints={"fissionable": True}))
    except TypeError:
        return openmc.IndependentSource(space=openmc.stats.Box(lo, hi, only_fissionable=True))

def _periodic_or_reflective_planes(pitch_cm: float):
    x0 = openmc.XPlane(x0=-pitch_cm/2.0)
    x1 = openmc.XPlane(x0=+pitch_cm/2.0)
    y0 = openmc.YPlane(y0=-pitch_cm/2.0)
    y1 = openmc.YPlane(y0=+pitch_cm/2.0)
    try:
        x0.boundary_type = "periodic"
        x1.boundary_type = "periodic"
        y0.boundary_type = "periodic"
        y1.boundary_type = "periodic"
        x0.periodic_surface = x1
        x1.periodic_surface = x0
        y0.periodic_surface = y1
        y1.periodic_surface = y0
    except Exception:
        x0.boundary_type = x1.boundary_type = "reflective"
        y0.boundary_type = y1.boundary_type = "reflective"
    return x0, x1, y0, y1

def build_cylindrical_unitcell(
    *,
    name: str,
    pitch_cm: float,
    inner_diameter_cm: float,
    steel_wall_in: float,
    reflector_water_in: float,
    ground_water_in: float,
    volume_L: float,
    u_mass_kg: float,
    enrichment_u235: float,
    solution_density_g_cm3: float,
    steel_density_g_cm3: float,
    settings: dict,
    z_margin_cm: float = 50.0
):
    # Compute fill height for specified volume in inner cylinder
    r_in = inner_diameter_cm / 2.0
    area_cm2 = math.pi * r_in * r_in
    height_cm = (volume_L * 1000.0) / area_cm2

    t_steel = steel_wall_in * INCH
    t_refl  = reflector_water_in * INCH
    t_ground = ground_water_in * INCH

    r_steel_out = r_in + t_steel
    r_refl_out  = r_steel_out + t_refl

    # Unit cell boundaries (x/y)
    x0, x1, y0, y1 = _periodic_or_reflective_planes(pitch_cm)
    cell_xy = (+x0) & (-x1) & (+y0) & (-y1)

    # Z boundaries (vacuum)
    z_bot = openmc.ZPlane(z0=-t_ground - z_margin_cm, boundary_type="vacuum")
    z_top = openmc.ZPlane(z0=height_cm + t_refl + z_margin_cm, boundary_type="vacuum")
    z0 = openmc.ZPlane(z0=0.0)
    z_fill_top = openmc.ZPlane(z0=height_cm)

    # Cylinders
    cyl_in = openmc.ZCylinder(r=r_in)
    cyl_steel_out = openmc.ZCylinder(r=r_steel_out)
    cyl_refl_out  = openmc.ZCylinder(r=r_refl_out)

    # Regions
    mix_region = (-cyl_in) & (+z0) & (-z_fill_top) & cell_xy
    steel_region = (+cyl_in) & (-cyl_steel_out) & (+z0) & (-z_fill_top) & cell_xy

    # Water reflector around unit (side + top/bottom extension by t_refl)
    z_refl_bot = openmc.ZPlane(z0=-t_refl)
    z_refl_top = openmc.ZPlane(z0=height_cm + t_refl)
    water_refl_region = (-cyl_refl_out) & (+z_refl_bot) & (-z_refl_top) & cell_xy & (~((-cyl_steel_out) & (+z0) & (-z_fill_top)))

    # Ground water slab (infinite in x/y via periodic cell)
    z_ground_bot = openmc.ZPlane(z0=-t_ground)
    ground_region = (+z_ground_bot) & (-z0) & cell_xy

    # Everything else is void (outside)
    outside_region = cell_xy & (+z_bot) & (-z_top) & (~(mix_region | steel_region | water_refl_region | ground_region))

    # Materials
    steel = make_steel_sae304(density_g_cm3=steel_density_g_cm3)
    water = make_water()
    mix, rho_used = make_u_plus_water_mixture(
        name=f"{name}_mix",
        volume_L=volume_L,
        u_mass_kg=u_mass_kg,
        enrichment_u235=enrichment_u235,
        total_density_g_cm3=solution_density_g_cm3
    )

    cells = [
        openmc.Cell(name="mix", region=mix_region, fill=mix),
        openmc.Cell(name="steel", region=steel_region, fill=steel),
        openmc.Cell(name="water_reflector", region=water_refl_region, fill=water),
        openmc.Cell(name="ground_water", region=ground_region, fill=water),
        openmc.Cell(name="outside", region=outside_region)
    ]

    geom = openmc.Geometry(openmc.Universe(cells=cells))
    mats = openmc.Materials([mix, steel, water])

    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.batches = int(settings["batches"])
    s.inactive = int(settings["inactive"])
    s.particles = int(settings["particles"])

    # Source inside mix
    src_lo = (-0.6*r_in, -0.6*r_in, 0.1*height_cm)
    src_hi = ( 0.6*r_in,  0.6*r_in, 0.9*height_cm)
    s.source = _src_box(src_lo, src_hi)

    model = openmc.Model(geometry=geom, materials=mats, settings=s)
    meta = {
        "height_cm": height_cm,
        "rho_used": rho_used,
        "outer_diameter_cm": 2.0 * r_steel_out,
        "outer_diameter_with_refl_cm": 2.0 * r_refl_out
    }
    return model, meta
