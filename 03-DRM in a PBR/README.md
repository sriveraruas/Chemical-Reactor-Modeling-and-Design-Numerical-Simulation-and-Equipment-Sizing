# Module 03 — Isothermal Packed-Bed Reactor

## Overview

This module extends the earlier reactor comparison into a multireaction, isothermal packed-bed reactor study. It integrates species balances and hydrodynamic effects into a single numerical framework.

## Computational approach

- Literature-based reaction kinetics for mixed methane reforming.
- Coupled differential species balances.
- Pressure-drop modeling and variable gas composition.
- Numerical integration using SciPy's `solve_ivp`.
- Comparative analysis of two operating scenarios.

## Findings

The report illustrates how changes in operating assumptions affect predicted reactor performance and sizing. It also corrects several modeling assumptions inherited from the preceding module. The results are computational predictions rather than experimental or industrial validation.

<img width="679" height="546" alt="image" src="https://github.com/user-attachments/assets/731a8c60-028c-4ae0-86ab-cd6b089a32f5" />
<img width="681" height="539" alt="image" src="https://github.com/user-attachments/assets/50b95827-7c92-4869-b342-ba5bed8b5632" />


## Limitations

The isothermal assumption excludes thermal coupling. Catalyst effectiveness was assumed rather than experimentally established. The secondary steam-reforming reaction is mislabeled in the reaction list relative to the species balances; the stoichiometry and implementation should be reconciled before quantitative reuse.

## Computational files

The report identifies `PBR.py` as the principal simulation script.

## Documentation and files

- Original academic report (Spanish): `DRM in a PBR.pdf`.
- Computational files: `PBR.py`.

## Academic context

Chemical Reaction Engineering, Universidad Nacional de Colombia, Facultad de Minas, 2025.

Report authors: Juan Andrés Aguiar García, Santiago Pérez Gélvez, Sebastián Rivera Rúa, and David Alejandro Villegas Castaño.

## References

- Park et al. (2014), *Modeling and optimization of the mixed reforming of methane: Maximizing CO₂ utilization for non-equilibrated reaction*, Fuel 115, 357–365. [Article](https://www.sciencedirect.com/science/article/pii/S0016236113006340).
- See the original report for the complete bibliography.
