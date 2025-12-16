import math
import openmc
from a2_materials import make_water, make_steel_sae304, make_u_plus_water_mixture

INCH = 2.54

def _src_box(bounds, only_fissionable=True):
    # Compatibility across OpenMC versions: use constraints if available.
    try:
        if only_fissionable:
            return openmc.IndependentSource(
                space=openmc.stats.Box(bounds[0], bounds[1], constraints={"fissionable": True})
            )
        return openmc.IndependentSource(space=openmc.stats.Box(bounds[0], bounds[1]))
    except TypeError:
        # Older API
        return openmc.IndependentSource(space=openmc.stats.Box(bounds[0], bounds[1], only_fissionable=only_fissionable))

def build_centrifuge_model(
    *,
    name: str,
    length_in: float,
    outer_diam_in: float,
    bowl_diam_in: float,
    core_diam_in: float,
    fin_thickness_in: float,
    num_fins: int,
    reflector_in: float,
    endcap_thickness_in: float,
    steel_density: float,
    u_mass_kg: float,
    enrichment_u235: float,
    solution_density_g_cm3: float,
    settings: dict
):
    # Convert & geometry
    L = length_in * INCH
    r_outer = 0.5 * outer_diam_in * INCH
    r_bowl  = 0.5 * bowl_diam_in  * INCH
    r_core  = 0.5 * core_diam_in  * INCH
    t_fin   = fin_thickness_in * INCH
    refl    = reflector_in * INCH
    t_cap   = endcap_thickness_in * INCH

    # Surfaces
    cyl_outer = openmc.ZCylinder(r=r_outer)
    cyl_bowl  = openmc.ZCylinder(r=r_bowl)
    cyl_core  = openmc.ZCylinder(r=r_core)
    cyl_refl  = openmc.ZCylinder(r=r_outer + refl)

    z0 = 0.0
    z1 = L
    z0_cap = z0 - t_cap
    z1_cap = z1 + t_cap
    z0_refl = z0_cap - refl
    z1_refl = z1_cap + refl

    z_bot     = openmc.ZPlane(z0)
    z_top     = openmc.ZPlane(z1)
    z_bot_cap = openmc.ZPlane(z0_cap)
    z_top_cap = openmc.ZPlane(z1_cap)
    z_bot_refl = openmc.ZPlane(z0_refl)
    z_top_refl = openmc.ZPlane(z1_refl)

    # Vacuum boundary box
    pad = 2.0
    bx = r_outer + refl + pad
    x_min = openmc.XPlane(x0=-bx, boundary_type="vacuum")
    x_max = openmc.XPlane(x0=+bx, boundary_type="vacuum")
    y_min = openmc.YPlane(y0=-bx, boundary_type="vacuum")
    y_max = openmc.YPlane(y0=+bx, boundary_type="vacuum")

    # Fin regions (2 orthogonal “blades” => 4 fins)
    # Fin spans from r_core to r_bowl, with thickness t_fin.
        # --- Fin regions (4 blades) ---
    # Create planes once, then use + / - to form halfspaces (Regions)

    X_core_p = openmc.XPlane(x0=+r_core)
    X_bowl_p = openmc.XPlane(x0=+r_bowl)
    X_bowl_m = openmc.XPlane(x0=-r_bowl)
    X_core_m = openmc.XPlane(x0=-r_core)

    Y_core_p = openmc.YPlane(y0=+r_core)
    Y_bowl_p = openmc.YPlane(y0=+r_bowl)
    Y_bowl_m = openmc.YPlane(y0=-r_bowl)
    Y_core_m = openmc.YPlane(y0=-r_core)

    Y_fin_m = openmc.YPlane(y0=-t_fin/2)
    Y_fin_p = openmc.YPlane(y0=+t_fin/2)
    X_fin_m = openmc.XPlane(x0=-t_fin/2)
    X_fin_p = openmc.XPlane(x0=+t_fin/2)

    # +x fin: r_core < x < r_bowl, |y| < t_fin/2
    fin_x  = (+X_core_p) & (-X_bowl_p) & (+Y_fin_m) & (-Y_fin_p)

    # -x fin: -r_bowl < x < -r_core, |y| < t_fin/2
    fin_xm = (+X_bowl_m) & (-X_core_m) & (+Y_fin_m) & (-Y_fin_p)

    # +y fin: r_core < y < r_bowl, |x| < t_fin/2
    fin_y  = (+Y_core_p) & (-Y_bowl_p) & (+X_fin_m) & (-X_fin_p)

    # -y fin: -r_bowl < y < -r_core, |x| < t_fin/2
    fin_ym = (+Y_bowl_m) & (-Y_core_m) & (+X_fin_m) & (-X_fin_p)

    fins_xy = fin_x | fin_xm | fin_y | fin_ym

    # Regions inside working length
    within_len = (+z_bot) & (-z_top)

    # Steel structure
    steel_core_region = (-cyl_core) & within_len
    steel_fins_region = fins_xy & (-cyl_bowl) & (+cyl_core) & within_len
    steel_shell_region = (+cyl_bowl) & (-cyl_outer) & within_len
    steel_endcaps_region = (-cyl_outer) & ((+z_bot_cap & -z_bot) | (+z_top & -z_top_cap))

    # Fissile mixture occupies bowl volume excluding steel core + fins
    bowl_region = (-cyl_bowl) & within_len
    mixture_region = bowl_region & (+cyl_core) & (~steel_fins_region)

    # 1" water reflector around centrifuge
    water_region = (-cyl_refl) & (+z_bot_refl) & (-z_top_refl) & (
        (+cyl_outer) | (-z_bot_cap) | (+z_top_cap)
    )

    outside_region = (+x_min) & (-x_max) & (+y_min) & (-y_max) & (
        (+cyl_refl) | (-z_bot_refl) | (+z_top_refl)
    )

    # Materials
    steel = make_steel_sae304(density_g_cm3=steel_density)
    water = make_water()

    # Mixture volume = bowl area minus core/fin steel volumes (approx via region volume isn’t trivial here)
    # Use a conservative simplification: use full bowl cylinder volume as mixture volume for material density calculation.
    bowl_vol_cm3 = math.pi * (r_bowl**2) * L
    bowl_vol_L = bowl_vol_cm3 / 1000.0

    mix, rho_used = make_u_plus_water_mixture(
        name=f"{name}_mix",
        volume_L=bowl_vol_L,
        u_mass_kg=u_mass_kg,
        enrichment_u235=enrichment_u235,
        total_density_g_cm3=solution_density_g_cm3
    )

    cells = [
        openmc.Cell(name="mix_in_bowl", region=mixture_region, fill=mix),
        openmc.Cell(name="steel_core", region=steel_core_region, fill=steel),
        openmc.Cell(name="steel_fins", region=steel_fins_region, fill=steel),
        openmc.Cell(name="steel_shell", region=steel_shell_region, fill=steel),
        openmc.Cell(name="steel_endcaps", region=steel_endcaps_region, fill=steel),
        openmc.Cell(name="water_reflector", region=water_region, fill=water),
        openmc.Cell(name="outside", region=outside_region)
    ]

    geom = openmc.Geometry(openmc.Universe(cells=cells))
    mats = openmc.Materials([mix, steel, water])

    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.batches = int(settings["batches"])
    s.inactive = int(settings["inactive"])
    s.particles = int(settings["particles"])

    # Source in bowl region
    bbox = ((-0.8*r_bowl, -0.8*r_bowl, 0.1*L), (0.8*r_bowl, 0.8*r_bowl, 0.9*L))
    s.source = _src_box(bbox, only_fissionable=True)

    model = openmc.Model(geometry=geom, materials=mats, settings=s)
    meta = {"bowl_volume_L": bowl_vol_L, "rho_used": rho_used}
    return model, meta

def build_nitric_bath_model(
    *,
    name: str,
    inner_L_in: float,
    inner_W_in: float,
    inner_H_in: float,
    wall_in: float,
    reflector_in: float,
    steel_density: float,
    spill_volume_L: float,
    u_mass_kg: float,
    enrichment_u235: float,
    solution_density_g_cm3: float,
    settings: dict
):
    L = inner_L_in * INCH
    W = inner_W_in * INCH
    H = inner_H_in * INCH
    t = wall_in * INCH
    refl = reflector_in * INCH

    # Inner cavity surfaces
    x0 = openmc.XPlane(x0=0.0)
    x1 = openmc.XPlane(x0=L)
    y0 = openmc.YPlane(y0=0.0)
    y1 = openmc.YPlane(y0=W)
    z0 = openmc.ZPlane(z0=0.0)
    z1 = openmc.ZPlane(z0=H)

    inner_region = (+x0) & (-x1) & (+y0) & (-y1) & (+z0) & (-z1)

    # Steel walls: outer box minus inner
    X0 = openmc.XPlane(x0=-t)
    X1 = openmc.XPlane(x0=L+t)
    Y0 = openmc.YPlane(y0=-t)
    Y1 = openmc.YPlane(y0=W+t)
    Z0 = openmc.ZPlane(z0=-t)
    Z1 = openmc.ZPlane(z0=H+t)

    outer_region = (+X0) & (-X1) & (+Y0) & (-Y1) & (+Z0) & (-Z1)
    steel_region = outer_region & (~inner_region)

    # Water reflector around outer box
    XR0 = openmc.XPlane(x0=-t-refl)
    XR1 = openmc.XPlane(x0=L+t+refl)
    YR0 = openmc.YPlane(y0=-t-refl)
    YR1 = openmc.YPlane(y0=W+t+refl)
    ZR0 = openmc.ZPlane(z0=-t-refl)
    ZR1 = openmc.ZPlane(z0=H+t+refl)

    refl_region = (+XR0) & (-XR1) & (+YR0) & (-YR1) & (+ZR0) & (-ZR1)
    water_refl_region = refl_region & (~outer_region)

    # Vacuum boundary (slightly beyond reflector)
    pad = 2.0
    VX0 = openmc.XPlane(x0=-t-refl-pad, boundary_type="vacuum")
    VX1 = openmc.XPlane(x0=L+t+refl+pad, boundary_type="vacuum")
    VY0 = openmc.YPlane(y0=-t-refl-pad, boundary_type="vacuum")
    VY1 = openmc.YPlane(y0=W+t+refl+pad, boundary_type="vacuum")
    VZ0 = openmc.ZPlane(z0=-t-refl-pad, boundary_type="vacuum")
    VZ1 = openmc.ZPlane(z0=H+t+refl+pad, boundary_type="vacuum")

    vacuum_region = (+VX0) & (-VX1) & (+VY0) & (-VY1) & (+VZ0) & (-VZ1)
    outside_region = vacuum_region & (~refl_region)

    # Spill region: a puddle on the floor, using full bath footprint, height set by spill volume
    inner_area_cm2 = (L * W)
    spill_vol_cm3 = spill_volume_L * 1000.0
    spill_h = spill_vol_cm3 / inner_area_cm2
    if spill_h > H:
        raise ValueError(f"Spill height {spill_h:.2f} cm exceeds bath depth {H:.2f} cm. Reduce spill_volume_L or increase bath depth.")

    z_spill = openmc.ZPlane(z0=spill_h)
    spill_region = (+x0) & (-x1) & (+y0) & (-y1) & (+z0) & (-z_spill)
    rest_fluid_region = inner_region & (~spill_region)

    steel = make_steel_sae304(density_g_cm3=steel_density)
    water = make_water()

    mix, rho_used = make_u_plus_water_mixture(
        name=f"{name}_spill_mix",
        volume_L=spill_volume_L,
        u_mass_kg=u_mass_kg,
        enrichment_u235=enrichment_u235,
        total_density_g_cm3=solution_density_g_cm3
    )

    cells = [
        openmc.Cell(name="spill_mix", region=spill_region, fill=mix),
        openmc.Cell(name="bath_fluid", region=rest_fluid_region, fill=water),
        openmc.Cell(name="steel_walls", region=steel_region, fill=steel),
        openmc.Cell(name="water_reflector", region=water_refl_region, fill=water),
        openmc.Cell(name="outside", region=outside_region)
    ]

    geom = openmc.Geometry(openmc.Universe(cells=cells))
    mats = openmc.Materials([mix, steel, water])

    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.batches = int(settings["batches"])
    s.inactive = int(settings["inactive"])
    s.particles = int(settings["particles"])

    # Source in spill region
    bbox = ((0.05*L, 0.05*W, 0.0), (0.95*L, 0.95*W, float(spill_h)))
    s.source = _src_box(bbox, only_fissionable=True)

    model = openmc.Model(geometry=geom, materials=mats, settings=s)
    meta = {"spill_height_cm": float(spill_h), "rho_used": rho_used}
    return model, meta
