# OpenMC Criticality Safety Evaluation for a Uranium Precipitation Process

This repository contains an academic nuclear criticality safety evaluation for a single-batch uranium precipitation process. The analysis uses Python and OpenMC to model normal operating conditions and credible upset scenarios for uranium-bearing solution handled in tanks, a centrifuge, a nitric-acid bath, and safe bottles.

> **Scope and disclaimer:** This work was completed for academic study. It is not an approved nuclear criticality safety evaluation, operating limit, or authorization basis for a real facility.

## Project objective

The project evaluates whether modeled process configurations satisfy the acceptance criterion

```text
k_eff + 2σ ≤ 0.97
```

where `k_eff` is the calculated effective neutron multiplication factor and `σ` is the Monte Carlo standard deviation reported by OpenMC.

The baseline process model represents a 9 L batch containing 2.7 kg of uranium enriched to 90% U-235. Parametric studies vary geometry, material loading, reflection, and spacing to identify limiting configurations and evaluate sensitivity to credible deviations from normal operation.

## Analysis coverage

### Normal conditions

- **Tank diameter and safe-bottle evaluation**
  - Varies cylindrical tank diameter while preserving the 9 L solution volume.
  - Computes the corresponding solution height for each geometry.
  - Includes stainless-steel walls/endcaps and water reflection.
  - Evaluates a fixed safe-bottle geometry.

- **Centrifuge and nitric-acid bath evaluation**
  - Models uranium-bearing process equipment and surrounding materials.
  - Sweeps relevant dimensions and operating tolerances.

- **Equipment and safe-bottle spacing**
  - Evaluates interaction between multiple units.
  - Includes both idealized and finite-array spacing studies.

### Upset conditions

- **Geometry distortion**
  - Examines departures from nominal vessel and centrifuge geometry.

- **Flooding and added reflection**
  - Evaluates increased neutron reflection caused by surrounding water.

- **Overmass and over-concentration**
  - Sweeps uranium mass and solution-density multipliers in the limiting tank geometry.

## Representative result

For the normal-condition tank-diameter sweep, the calculated `k_eff + 2σ` rises as the cylindrical geometry approaches a more reactive height-to-diameter ratio, reaches a maximum near the middle of the sweep, and then decreases for wider, shallower configurations. The included results file reports, for example:

| Inner diameter | Computed height | `k_eff` | `k_eff + 2σ` |
|---:|---:|---:|---:|
| 18 cm | 35.37 cm | 0.92527 | 0.92656 |
| 20 cm | 28.65 cm | 0.96299 | 0.96414 |
| 22 cm | 23.68 cm | 0.98192 | 0.98309 |
| 24 cm | 19.89 cm | 0.98428 | 0.98558 |

These values illustrate why geometry optimization and conservative acceptance criteria are central to criticality-safety design. Review the complete CSV and output files before drawing conclusions about any case.

## Modeling approach

The OpenMC models use:

- Continuous-energy Monte Carlo neutron transport
- Eigenvalue calculations for `k_eff`
- Python-defined constructive solid geometry
- Uranium solution, stainless steel, and water materials
- Vacuum outer boundaries
- Configurable batch, inactive-cycle, and particle settings
- Parameter sweeps that export results for comparison

A representative tank model constructs a cylindrical solution region, stainless-steel side wall and endcaps, a surrounding water reflector, and a vacuum boundary. The fill height is calculated from the specified vessel diameter and solution volume.

## Repository structure

```text
.
├── Normal conditions/
│   ├── Subcritical limits on tanks + safe bottle/
│   ├── Subcriticality of Centrifuge and Nitric Acid Bath/
│   └── Subcritical Limits on Equipment and Safe Bottle Spacing/
├── Upset conditions/
│   ├── Geometry distortion upset/
│   ├── Flooding added reflection upset/
│   └── Overmass over-concentration upset/
└── README.md
```

Each study directory contains some combination of:

- `*_model.py` — geometry and OpenMC model construction
- `*_materials.py` — material definitions
- `run_*.py` — parameter-sweep drivers
- `*_config.json` — model and run configuration
- `results/` or `*.out` — calculated outputs

## Software requirements

- Python 3.10 or newer recommended
- OpenMC
- NumPy
- pandas and Matplotlib for post-processing where used
- Nuclear data compatible with the installed OpenMC version

OpenMC installation and nuclear-data configuration are platform dependent. Confirm that `openmc` imports successfully and that the cross-section library is configured before running a study.

## Running a representative study

From the desired study directory, run its sweep script. For example:

```bash
cd "Normal conditions/Subcritical limits on tanks + safe bottle"
python run_a1_sweep.py
```

For the overmass and over-concentration case:

```bash
cd "Upset conditions/Overmass over-concentration upset"
python run_overmass_sweeps.py
```

Review the corresponding configuration file before running. Monte Carlo calculations may require substantial computation time.

## Interpreting the results

A complete review should consider:

1. Whether `k_eff + 2σ` satisfies the specified acceptance criterion.
2. Whether the modeled geometry and material assumptions conservatively bound the intended case.
3. Whether enough particle histories were used to obtain suitable statistical precision.
4. Whether trends are smooth and physically reasonable across each parameter sweep.
5. Whether the selected nuclear data, temperatures, densities, and enrichment values match the stated design basis.

## My contribution

I developed the Python/OpenMC models and criticality-safety evaluation workflow, defined the acceptance criterion, implemented parameter sweeps for normal and upset conditions, reviewed the calculated trends, and documented the engineering conclusions for the academic project.

## Limitations

- The repository preserves the original course-project organization, including folder names with spaces.
- Results are model-dependent and should not be generalized beyond the stated assumptions.
- This repository does not replace independent verification, validation, benchmark comparison, or formal nuclear criticality safety review.
- Some output files may be large because they preserve calculation results and supporting artifacts.

## References

- OpenMC documentation
- ENDF/B-VIII nuclear data used by the project environment
- Course guidance and nuclear criticality safety methods applied in the accompanying evaluation
