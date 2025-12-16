import math
import openmc
from a3_materials import make_water, make_steel_sae304, make_u_plus_water_mixture

INCH = 2.54

def _src_box(lo, hi):
    # Works across OpenMC versions
    try:
        return openmc.IndependentSource(space=openmc.stats.Box(lo, hi, constraints={"fissionable": True}))
    except TypeError:
        return openmc.IndependentSource(space=openmc.stats.Box(lo, hi, only_fissionable=True))

def build_unit_universe(
    *,
    name: str,
    inner_diameter_cm: float,
    steel_wall_cm: float,
    volume_L: float,
    u_mass_kg: float,
    enrichment_u235: float,
    solution_density_g_cm3: float,
    steel_density_g_cm3: float
):
    r_in = inner_diameter_cm / 2.0
    h_cm = (volume_L * 1000.0) / (math.pi * r_in * r_in)

    cyl_in = openmc.ZCylinder(r=r_in)
    cyl_out = openmc.ZCylinder(r=r_in + steel_wall_cm)

    z0 = openmc.ZPlane(z0=0.0)
    z1 = openmc.ZPlane(z0=h_cm)

    mix_region = (-cyl_in) & (+z0) & (-z1)
    steel_region = (+cyl_in) & (-cyl_out) & (+z0) & (-z1)

    # Everything else in the unit cell is void (unfilled)
    mix, rho_used = make_u_plus_water_mixture(
        name=f"{name}_mix",
        volume_L=volume_L,
        u_mass_kg=u_mass_kg,
        enrichment_u235=enrichment_u235,
        total_density_g_cm3=solution_density_g_cm3
    )
    steel = make_steel_sae304(density_g_cm3=steel_density_g_cm3)

    c_mix = openmc.Cell(name="mix", region=mix_region, fill=mix)
    c_steel = openmc.Cell(name="steel", region=steel_region, fill=steel)

    # IMPORTANT: fill the rest of the lattice tile volume (outside the cylinder) as void
    void_region = (+cyl_out) & (+z0) & (-z1)
    c_void = openmc.Cell(name="void_outside_cylinder", region=void_region)  # vacuum/void

    univ = openmc.Universe(name=name, cells=[c_mix, c_steel, c_void])

    meta = {
        "fill_height_cm": h_cm,
        "outer_diameter_cm": 2.0 * (r_in + steel_wall_cm),
        "rho_used": rho_used
    }
    return univ, [mix, steel], meta

def build_finite_array_model(
    *,
    case_name: str,
    n: int,
    pitch_cm: float,
    inner_diameter_cm: float,
    steel_wall_cm: float,
    ground_water_in: float,
    room_padding_cm: float,
    volume_L: float,
    u_mass_kg: float,
    enrichment_u235: float,
    solution_density_g_cm3: float,
    steel_density_g_cm3: float,
    settings: dict
):
    # Unit universe
    unit_univ, mats_unit, meta = build_unit_universe(
        name=f"{case_name}_unit",
        inner_diameter_cm=inner_diameter_cm,
        steel_wall_cm=steel_wall_cm,
        volume_L=volume_L,
        u_mass_kg=u_mass_kg,
        enrichment_u235=enrichment_u235,
        solution_density_g_cm3=solution_density_g_cm3,
        steel_density_g_cm3=steel_density_g_cm3
    )

    # Lattice region extents
    side_cm = n * pitch_cm
    x_min = -side_cm/2.0
    x_max = +side_cm/2.0
    y_min = -side_cm/2.0
    y_max = +side_cm/2.0

    # Build lattice
    lat = openmc.RectLattice(name=f"{case_name}_lat")
    lat.pitch = (pitch_cm, pitch_cm)
    lat.lower_left = (x_min, y_min)
    lat.universes = [[unit_univ for _ in range(n)] for __ in range(n)]
    outer_void = openmc.Universe(name="outer_void")
    outer_void.add_cell(openmc.Cell(name="outer_void_cell"))  # region=None => fills all, void
    lat.outer = outer_void

    # Ground slab
    t_ground = ground_water_in * INCH

    # -----------------------------
    # Room boundary planes (vacuum)
    # -----------------------------
    X0 = openmc.XPlane(x0=x_min - room_padding_cm, boundary_type="vacuum")
    X1 = openmc.XPlane(x0=x_max + room_padding_cm, boundary_type="vacuum")
    Y0 = openmc.YPlane(y0=y_min - room_padding_cm, boundary_type="vacuum")
    Y1 = openmc.YPlane(y0=y_max + room_padding_cm, boundary_type="vacuum")

    t_ground = ground_water_in * INCH
    z_bot = openmc.ZPlane(z0=-t_ground - room_padding_cm, boundary_type="vacuum")
    z_top = openmc.ZPlane(z0=meta["fill_height_cm"] + room_padding_cm, boundary_type="vacuum")

    # -----------------------------
    # Footprint planes (shared!)
    # -----------------------------
    xL = openmc.XPlane(x0=x_min)
    xR = openmc.XPlane(x0=x_max)
    yB = openmc.YPlane(y0=y_min)
    yT = openmc.YPlane(y0=y_max)

    z_gb = openmc.ZPlane(z0=-t_ground)
    z0p  = openmc.ZPlane(z0=0.0)
    z1p  = openmc.ZPlane(z0=meta["fill_height_cm"])

    room_xy = (+X0) & (-X1) & (+Y0) & (-Y1)
    foot_xy = (+xL) & (-xR) & (+yB) & (-yT)

    # Side regions (explicit slabs, no complements)
    left_xy   = (+X0) & (-xL) & (+Y0) & (-Y1)
    right_xy  = (+xR) & (-X1) & (+Y0) & (-Y1)
    bottom_xy = (+xL) & (-xR) & (+Y0) & (-yB)
    top_xy    = (+xL) & (-xR) & (+yT) & (-Y1)
    side_xy = left_xy | right_xy | bottom_xy | top_xy

    # -----------------------------
    # Regions in Z
    # -----------------------------
    ground_region  = foot_xy & (+z_gb) & (-z0p)
    lattice_region = foot_xy & (+z0p) & (-z1p)
    above_region   = foot_xy & (+z1p) & (-z_top)
    below_region   = foot_xy & (+z_bot) & (-z_gb)
    side_region    = side_xy & (+z_bot) & (-z_top)

    # -----------------------------
    # Lattice outer universe must be valid
    # -----------------------------
    outer_void = openmc.Universe(name="outer_void")
    outer_void.add_cell(openmc.Cell(name="outer_void_cell"))  # region=None => fills all, void
    lat.outer = outer_void

    water = make_water()

    c_lattice = openmc.Cell(name="lattice_cell", region=lattice_region, fill=lat)
    c_ground  = openmc.Cell(name="ground_water", region=ground_region, fill=water)

    # Explicit void cells
    c_above = openmc.Cell(name="above_void", region=above_region)
    c_below = openmc.Cell(name="below_void", region=below_region)
    c_side  = openmc.Cell(name="side_void",  region=side_region)

    root = openmc.Universe(cells=[c_lattice, c_ground, c_above, c_below, c_side])
    geom = openmc.Geometry(root)


    mats = openmc.Materials(mats_unit + [water])

    # Settings
    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.batches = int(settings["batches"])
    s.inactive = int(settings["inactive"])
    s.particles = int(settings["particles"])

    # Source: in center unit region
    r_in = inner_diameter_cm / 2.0
    h = meta["fill_height_cm"]

    # Pick a tile index guaranteed to exist and be a real unit
    # For odd n (3x3), center tile; for even n (2x2), choose the "lower-left of the four central tiles"
    if n % 2 == 1:
        i = j = n // 2
    else:
        i = j = (n // 2) - 1

    # Lattice lower_left was set to (x_min, y_min)
    cx = x_min + (i + 0.5) * pitch_cm
    cy = y_min + (j + 0.5) * pitch_cm

    s.source = _src_box(
        (cx - 0.6*r_in, cy - 0.6*r_in, 0.1*h),
        (cx + 0.6*r_in, cy + 0.6*r_in, 0.9*h)
    )


    model = openmc.Model(geometry=geom, materials=mats, settings=s)

    meta_out = dict(meta)
    meta_out.update({
        "n": n,
        "pitch_cm": pitch_cm,
        "edge_to_edge_cm": pitch_cm - meta["outer_diameter_cm"],
        "side_cm": side_cm
    })
    return model, meta_out
