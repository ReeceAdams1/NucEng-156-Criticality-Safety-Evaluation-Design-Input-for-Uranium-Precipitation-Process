from __future__ import annotations
import math
import openmc

INCH_TO_CM = 2.54
AVOGADRO = 6.02214076e23

def _atoms_per_barn_cm(n_cm3: float) -> float:
    return n_cm3 * 1.0e-24

def make_steel_sae304(density_g_cm3=8.0, temperature_K=294.0):
    wt = {"C":0.04,"Si":0.50,"P":0.023,"S":0.015,"Cr":19.0,"Mn":1.0,"Ni":9.25}
    wt["Fe"] = 100.0 - sum(wt.values())
    m = openmc.Material(name="SAE_304_SS")
    m.set_density("g/cm3", float(density_g_cm3))
    for el, w in wt.items():
        m.add_element(el, w, percent_type="wo")
    m.temperature = float(temperature_K)
    return m

def make_water(density_g_cm3=0.997, temperature_K=294.0):
    w = openmc.Material(name="Water")
    w.set_density("g/cm3", float(density_g_cm3))
    w.add_nuclide("H1", 2.0)
    w.add_nuclide("O16", 1.0)
    w.add_s_alpha_beta("c_H_in_H2O")
    w.temperature = float(temperature_K)
    return w

def make_u_plus_water_mixture(*, name, volume_L, u_mass_kg, enrichment_u235, total_density_g_cm3, temperature_K=294.0):
    vol_cm3 = float(volume_L) * 1000.0
    u_mass_g = float(u_mass_kg) * 1000.0

    min_rho = (u_mass_g / vol_cm3) * 1.01
    rho = max(float(total_density_g_cm3), min_rho)

    total_mass_g = rho * vol_cm3
    water_mass_g = total_mass_g - u_mass_g
    if water_mass_g <= 0:
        raise ValueError(f"Mixture invalid: density={rho:.3f} too low for U mass in volume.")

    m235 = u_mass_g * float(enrichment_u235)
    m238 = u_mass_g * (1.0 - float(enrichment_u235))

    n235_cm3 = (m235 / 235.0439299) * AVOGADRO / vol_cm3
    n238_cm3 = (m238 / 238.0507884) * AVOGADRO / vol_cm3

    nH2O_cm3 = (water_mass_g / 18.01528) * AVOGADRO / vol_cm3
    nH_cm3 = 2.0 * nH2O_cm3
    nO_cm3 = 1.0 * nH2O_cm3

    mat = openmc.Material(name=name)
    mat.set_density("sum")
    mat.add_nuclide("U235", _atoms_per_barn_cm(n235_cm3))
    mat.add_nuclide("U238", _atoms_per_barn_cm(n238_cm3))
    mat.add_nuclide("H1",   _atoms_per_barn_cm(nH_cm3))
    mat.add_nuclide("O16",  _atoms_per_barn_cm(nO_cm3))
    mat.add_s_alpha_beta("c_H_in_H2O")
    mat.temperature = float(temperature_K)
    return mat

def build_model(case: dict) -> openmc.Model:
    T = 294.0

    # --- Convert inches -> cm ---
    L = case["length_in"] * INCH_TO_CM
    housing_od = case["housing_od_in"] * INCH_TO_CM
    bowl_id = case["bowl_id_in"] * INCH_TO_CM
    core_od = case["core_od_in"] * INCH_TO_CM
    wall_t = case.get("wall_thickness_in", 0.25) * INCH_TO_CM
    refl_t = case.get("water_reflector_in", 1.0) * INCH_TO_CM

    r_h_out = housing_od / 2.0
    r_h_in = r_h_out - wall_t
    r_bowl = bowl_id / 2.0
    r_core = core_od / 2.0

    if r_h_in <= r_bowl:
        raise ValueError("Housing inner radius must exceed bowl radius. Check wall_thickness_in or housing_od_in.")

    # --- Materials ---
    steel = make_steel_sae304(8.0, T)
    water = make_water(0.997, T)

    # Bowl volume sets mixture moderation (conservative + self-consistent)
    bowl_vol_cm3 = math.pi * (r_bowl**2) * L
    bowl_vol_L = bowl_vol_cm3 / 1000.0

    solution = make_u_plus_water_mixture(
        name="U_solution",
        volume_L=bowl_vol_L,
        u_mass_kg=case["u_mass_kg"],
        enrichment_u235=case["enrichment_u235"],
        total_density_g_cm3=case.get("total_density_g_cm3", 1.0),
        temperature_K=T
    )

    mats = openmc.Materials([solution, steel, water])

    # --- Surfaces ---
    z0 = openmc.ZPlane(z0=0.0, boundary_type="vacuum")
    z1 = openmc.ZPlane(z0=L, boundary_type="vacuum")

    cyl_h_out = openmc.ZCylinder(r=r_h_out)
    cyl_h_in  = openmc.ZCylinder(r=r_h_in)
    cyl_bowl  = openmc.ZCylinder(r=r_bowl)
    cyl_core  = openmc.ZCylinder(r=r_core)

    # Outer water reflector “shell”
    cyl_refl = openmc.ZCylinder(r=r_h_out + refl_t, boundary_type="vacuum")

    # --- Fin model (simple + conservative):
    # 4 fins: two oriented along x, two along y, made of steel.
    # Thickness chosen small; adjust if your drawing has exact fin thickness.
    fin_thickness = 0.20 * INCH_TO_CM  # TODO: set from drawing if known

    xp0 = openmc.XPlane(x0=0.0)
    yp0 = openmc.YPlane(y0=0.0)

    y_f1 = openmc.YPlane(y0=+fin_thickness/2)
    y_f2 = openmc.YPlane(y0=-fin_thickness/2)
    x_f1 = openmc.XPlane(x0=+fin_thickness/2)
    x_f2 = openmc.XPlane(x0=-fin_thickness/2)

    # Fin extents from core radius out to bowl radius
    fin_x_pos = (+xp0 & -cyl_bowl & +cyl_core & +y_f2 & -y_f1 & +z0 & -z1)
    fin_x_neg = (-xp0 & -cyl_bowl & +cyl_core & +y_f2 & -y_f1 & +z0 & -z1)
    fin_y_pos = (+yp0 & -cyl_bowl & +cyl_core & +x_f2 & -x_f1 & +z0 & -z1)
    fin_y_neg = (-yp0 & -cyl_bowl & +cyl_core & +x_f2 & -x_f1 & +z0 & -z1)

    fin_cells = [
        openmc.Cell(name="fin_x_pos", fill=steel, region=fin_x_pos),
        openmc.Cell(name="fin_x_neg", fill=steel, region=fin_x_neg),
        openmc.Cell(name="fin_y_pos", fill=steel, region=fin_y_pos),
        openmc.Cell(name="fin_y_neg", fill=steel, region=fin_y_neg),
    ]
    fins_region = fin_x_pos | fin_x_neg | fin_y_pos | fin_y_neg

    core_cell = openmc.Cell(name="core", fill=steel, region=-cyl_core & +z0 & -z1)

    # Solution is bowl minus core minus fins
    sol_region = (-cyl_bowl & +z0 & -z1) & ~( (-cyl_core & +z0 & -z1) | fins_region )
    sol_cell = openmc.Cell(name="solution", fill=solution, region=sol_region)

    # Water inside housing but outside bowl (conservative moderation)
    inside_housing_water = (-cyl_h_in & +z0 & -z1) & ~( -cyl_bowl & +z0 & -z1 )
    water_cell = openmc.Cell(name="inside_housing_water", fill=water, region=inside_housing_water)

    # Steel housing wall
    housing_wall = (+cyl_h_in & -cyl_h_out & +z0 & -z1)
    wall_cell = openmc.Cell(name="housing_wall", fill=steel, region=housing_wall)

    # Outer reflector water (1-inch around housing)
    refl_region = (-cyl_refl & +z0 & -z1) & ~( -cyl_h_out & +z0 & -z1 )
    refl_cell = openmc.Cell(name="water_reflector", fill=water, region=refl_region)

    universe = openmc.Universe(cells=[sol_cell, core_cell, water_cell, wall_cell, refl_cell] + fin_cells)
    geom = openmc.Geometry(universe)

    # --- Settings ---
    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = int(case.get("particles", 20000))
    settings.batches = int(case.get("batches", 200))
    settings.inactive = int(case.get("inactive", 50))

    # Start source only in fissionable regions (prevents “no fission sites banked”)
    ll = (-r_bowl, -r_bowl, 0.0)
    ur = (+r_bowl, +r_bowl, L)
    settings.source = openmc.Source(space=openmc.stats.Box(ll, ur, only_fissionable=True))

    model = openmc.Model(geometry=geom, materials=mats, settings=settings)
    return model
