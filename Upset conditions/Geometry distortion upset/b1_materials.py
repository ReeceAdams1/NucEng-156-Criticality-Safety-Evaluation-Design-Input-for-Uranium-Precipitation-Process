import openmc

AVOGADRO = 6.02214076e23

def _atoms_per_barn_cm(n_cm3: float) -> float:
    return n_cm3 * 1.0e-24

def make_steel_sae304(density_g_cm3=8.0, temperature_K=294.0):
    # wt% with Fe balance:
    wt = {
        "C": 0.04,
        "Si": 0.50,
        "P": 0.023,
        "S": 0.015,
        "Cr": 19.0,
        "Mn": 1.0,
        "Ni": 9.25,
    }
    wt["Fe"] = 100.0 - sum(wt.values())

    m = openmc.Material(name="SAE_304_SS")
    m.set_density("g/cm3", float(density_g_cm3))
    for el, w in wt.items():
        m.add_element(el, w, percent_type="wo")
    if temperature_K is not None:
        m.temperature = float(temperature_K)
    return m

def make_water(density_g_cm3=0.997, temperature_K=294.0):
    w = openmc.Material(name="Water")
    w.set_density("g/cm3", float(density_g_cm3))
    w.add_nuclide("H1", 2.0)
    w.add_nuclide("O16", 1.0)
    w.add_s_alpha_beta("c_H_in_H2O")
    if temperature_K is not None:
        w.temperature = float(temperature_K)
    return w

def make_u_plus_water_mixture(
    *,
    name: str,
    volume_L: float,
    u_mass_kg: float,
    enrichment_u235: float,
    total_density_g_cm3: float,
    temperature_K=294.0
):
    """
    Homogeneous mixture: U (U235/U238) + rest treated as H2O.
    total_density_g_cm3 must be high enough that total_mass > u_mass.
    """
    vol_cm3 = float(volume_L) * 1000.0
    u_mass_g = float(u_mass_kg) * 1000.0

    # Ensure density is physically consistent (at least slightly above U mass/volume)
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
    if temperature_K is not None:
        mat.temperature = float(temperature_K)
    return mat, rho


def make_materials() -> openmc.Materials:
    """
    IMPORTANT:
    Use the SAME values you used for your Normal Conditions model.
    Replace the constants below with your real mixture parameters.
    """

    TEMP_K = 294.0

    # ---- SOLUTION (FISSIONABLE) ----
    # TODO: Replace these 4 values with your real normal-condition inputs:
    SOLN_VOLUME_L = 1.0         # e.g., tank solution volume in liters
    U_MASS_KG     = 1.0         # e.g., uranium mass in the tank
    ENRICH_U235   = 0.05        # e.g., 5% enrichment -> 0.05
    RHO_G_CM3     = 1.2         # total mixture density (must be > U_mass/volume)

    solution, rho_used = make_u_plus_water_mixture(
        name="U_solution",
        volume_L=SOLN_VOLUME_L,
        u_mass_kg=U_MASS_KG,
        enrichment_u235=ENRICH_U235,
        total_density_g_cm3=RHO_G_CM3,
        temperature_K=TEMP_K
    )

    # ---- TANK WALL ----
    wall = make_steel_sae304(density_g_cm3=8.0, temperature_K=TEMP_K)

    # ---- OUTSIDE MEDIUM ----
    outside = make_water(density_g_cm3=0.997, temperature_K=TEMP_K)

    mats = openmc.Materials([solution, wall, outside])
    return mats
