# Module 04 — Non-Isothermal Reactor Design

## Overview

This module is the principal reactor-design study of the project. It extends the isothermal model to non-isothermal reactor configurations and examines the influence of thermal coupling on predicted performance.

## Engineering scope

- Coupled material and energy balances for a multitubular packed-bed reactor.
- Comparison of adiabatic, externally heated, and constant-wall-temperature model configurations.
- Investigation of pressure drop and species profiles.
- Complementary thermal steady-state analysis of a CSTR.

## Findings

The study demonstrates the importance of incorporating thermal effects in the modeling of endothermic reaction systems. It compares the trade-offs among the modeled configurations and identifies the preferred configuration within its academic assumptions. The report does not establish industrial feasibility or experimental validation.

<img width="869" height="489" alt="Captura de pantalla 2026-12-08 122800" src="https://github.com/user-attachments/assets/2822bda9-de5b-4dda-b436-3a93f1922c42" />
<img width="722" height="570" alt="Captura de pantalla 2026-12-08 122815" src="https://github.com/user-attachments/assets/cd996658-b689-4a10-b74e-048ef4ccb72e" />
<img width="728" height="573" alt="Captura de pantalla 2026-12-08 122830" src="https://github.com/user-attachments/assets/0f6a2905-f81c-40c2-bf15-49b3754fd415" />
<img width="714" height="578" alt="Captura de pantalla 2026-12-08 122848" src="https://github.com/user-attachments/assets/4b756eb1-fb22-4123-9710-956e98263029" />


## Limitations

The heat capacities and overall heat-transfer coefficient are simplified inputs. The heat-transfer area basis, flow allocation, and boundary-condition implementation require verification against the code. The CSTR steady-state stability sign convention also warrants review. This is a conceptual simulation study, not a construction or operating specification.

## Computational files

The report identifies `PBR.py`, `PBR_m.py`, and `CSTR.ipynb`.

## Documentation and files

- Original academic report (Spanish): `DRM in non-isothermal reactor.pdf`.
- Computational files: `PBR.py`, `PBR_m.py`, and `CSTR.ipynb`

The source code and workbooks have not yet been reviewed; execution instructions and dependencies will be documented after verification.

## Academic context

Chemical Reaction Engineering, Universidad Nacional de Colombia, Facultad de Minas, 2025.

Report authors: Juan Andrés Aguiar García, Santiago Pérez Gélvez, Sebastián Rivera Rúa, and David Alejandro Villegas Castaño.

## References

- Park et al. (2014), *Modeling and optimization of the mixed reforming of methane: Maximizing CO₂ utilization for non-equilibrated reaction*, Fuel 115, 357–365. [Article](https://www.sciencedirect.com/science/article/pii/S0016236113006340).
- See the original report for the complete bibliography.
