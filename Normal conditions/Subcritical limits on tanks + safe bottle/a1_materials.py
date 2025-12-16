import math
import openmc

AVOGADRO = 6.02214076e23

def _atoms_per_barn_cm(number_density_cm3: float) -> float:
    # OpenMC expects atom density in atoms/b-cm = atoms/cm3 * 1e-24
    return number_density_cm3 * 1.0e-24

import openmc

def make_steel(name="SAE_304_SS", density_g_cm3=8.0, temperature_K=294.0):
    """
    SAE 304 stainless, wt%:
      C 0.04
      Si 0.5
      P 0.023
      S 0.015
      Cr 19.0
      Mn 1.0
      Ni 9.25
      Fe balance

    Natural isotopic abundances are used for elements other than U by default in OpenMC.
    """
    wt = {
        "C": 0.04,
        "Si": 0.50,
        "P": 0.023,
        "S": 0.015,
        "Cr": 19.0,
        "Mn": 1.0,
        "Ni": 9.25,
    }
    fe_balance = 100.0 - sum(wt.values())  # Fe balance
    wt["Fe"] = fe_balance  # ~70.172

    m = openmc.Material(name=name)
    m.set_density("g/cm3", density_g_cm3)

    # Add by weight fraction (OpenMC normalizes internally)
    for el, w in wt.items():
        m.add_element(el, w, percent_type="wo")

    if temperature_K is not None:
        m.temperature = float(temperature_K)

    return m


def make_water(density_g_cm3=0.997, temperature_K=294.0):
    w = openmc.Material(name="Water")
    w.set_density("g/cm3", density_g_cm3)
    w.add_nuclide("H1", 2.0)
    w.add_nuclide("O16", 1.0)
    w.add_s_alpha_beta("c_H_in_H2O")
    if temperature_K is not None:
        w.temperature = float(temperature_K)
    return w

def make_u_solution_as_u_plus_water(
    *,
    name: str,
    volume_liters: float,
    u_mass_kg: float,
    enrichment_u235: float,
    total_density_g_cm3: float,
    temperature_K=None
):
    """
    Build a homogeneous mixture:
      - uranium mass fixed (u_mass_kg) split into U235/U238 by enrichment
      - remaining mass (to meet total mixture density) treated as H2O

    This is a pragmatic model so you can generate the A1 keff curves quickly.
    If you have chemical formula-based compositions, replace this function.
    """
    vol_cm3 = volume_liters * 1000.0  # 1 L = 1000 cm3
    total_mass_g = total_density_g_cm3 * vol_cm3

    u_mass_g = u_mass_kg * 1000.0
    if u_mass_g >= total_mass_g:
        raise ValueError(
            f"U mass ({u_mass_g:.1f} g) exceeds total mixture mass ({total_mass_g:.1f} g). "
            "Increase mixture density or reduce U mass / volume."
        )

    water_mass_g = total_mass_g - u_mass_g

    # Uranium isotopic split by mass fraction
    m235 = u_mass_g * enrichment_u235
    m238 = u_mass_g * (1.0 - enrichment_u235)

    # Convert to atoms/cm3
    # mol = g / (g/mol)
    n235_cm3 = (m235 / 235.0439299) * AVOGADRO / vol_cm3
    n238_cm3 = (m238 / 238.0507884) * AVOGADRO / vol_cm3

    # Water atoms
    # mol water = g / 18.01528
    nH2O_cm3 = (water_mass_g / 18.01528) * AVOGADRO / vol_cm3
    nH_cm3 = 2.0 * nH2O_cm3
    nO_cm3 = 1.0 * nH2O_cm3

    mat = openmc.Material(name=name)
    # Use atom density mode (sum of atom densities). OpenMC will normalize.
    mat.set_density("sum")

    mat.add_nuclide("U235", _atoms_per_barn_cm(n235_cm3))
    mat.add_nuclide("U238", _atoms_per_barn_cm(n238_cm3))
    mat.add_nuclide("H1",   _atoms_per_barn_cm(nH_cm3))
    mat.add_nuclide("O16",  _atoms_per_barn_cm(nO_cm3))
    mat.add_s_alpha_beta("c_H_in_H2O")

    if temperature_K is not None:
        mat.temperature = float(temperature_K)

    return mat
