# Module 05 — Process Control and Safety

## Overview

This final module complements the reactor-design study with dynamic modeling, feedback control, and preliminary process-safety assessment of a non-isothermal CSTR. It is a separate control case study, not a dynamic implementation of the selected packed-bed reactor.

## Methodology

- Dynamic species and energy balance formulation.
- Numerical linearization using finite differences in MATLAB.
- State-space representation and transfer-function analysis.
- Open-loop and closed-loop simulation in Simulink.
- Automatically tuned PID feedback control.
- Conceptual cascade-control proposal and preliminary thermal-risk screening.

## Findings

The report demonstrates that feedback control attenuates the simulated temperature disturbance and restores the nominal response. Cascade control was proposed but not simulated. The thermal-risk classification is a preliminary academic assessment, not a comprehensive process-safety certification.

<img width="608" height="308" alt="image" src="https://github.com/user-attachments/assets/1182461d-974a-4ff4-aa3c-2a0218243d8d" />
<img width="611" height="310" alt="image" src="https://github.com/user-attachments/assets/5a08a56c-5bdd-4783-9dfb-22097c851059" />


## Limitations

The dynamic balance dimensions, thermal inventory assumptions, transfer-function consistency, and safety-screening assumptions require further verification. A complete hazard analysis is outside the scope of this study.

## Computational files

The report identifies MATLAB scripts `P1.m` and `U1.m`, Simulink models `open.slx` and `closed.slx`, and Python script `CSTRWGS.py`.

## Documentation and files

- Original academic report (Spanish): `Control loop and process safety.pdf`.
- Computational files: `CSTR_WGS`, `P1.m`, `U1.m`, `closed.slx`, `open.slx`.

## Academic context

Chemical Reaction Engineering, Universidad Nacional de Colombia, Facultad de Minas, 2025.

Report authors: Juan Andrés Aguiar García, Sebastián Rivera Rúa, and David Alejandro Villegas Castaño.

## References

- Park et al. (2014), *Modeling and optimization of the mixed reforming of methane: Maximizing CO₂ utilization for non-equilibrated reaction*, Fuel 115, 357–365. [Article](https://www.sciencedirect.com/science/article/pii/S0016236113006340).
- See the original report for the complete bibliography.
