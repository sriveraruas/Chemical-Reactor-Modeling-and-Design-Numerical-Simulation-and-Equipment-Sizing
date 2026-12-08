# Module 01 — Kinetics and Mass Transfer

## Overview

This study examines dry methane reforming (DRM) through literature-based kinetic characterization and assessment of catalytic mass-transfer limitations. It establishes the modeling foundation for the subsequent reactor studies.

## Methodology

- Interpretation of published conversion data and transformation into concentration–space-time observations.
- Nonlinear least-squares fitting of an apparent power-law model using Excel Solver.
- Python visualization of the fitted model and parity plot.
- Comparison of reaction and diffusion characteristic times and assessment of catalyst effectiveness.

## Model assessment

The report obtained a classical R² of 0.9595 and a mean percentage error of 3.5% for the fitted dataset. These are in-sample fit statistics, not independent experimental validation.

<img width="1116" height="474" alt="image" src="https://github.com/user-attachments/assets/add23b40-b385-4bc8-bfb8-9723090eae79" />

## Limitations

The simplified model uses only four literature-derived observations and represents the effects of other species implicitly. The transport assessment is based on inlet conditions rather than a spatially varying model. Some temperature and flow-unit labels in the report require checking before reuse.

## Supporting files

The report identifies `Kinetics.xlsx` and `Characteristic times.xlsx`. 

## Documentation and files

- Original academic report (Spanish): `Reaction kinetics and transport phenomena.pdf`.
- Computational files: `Characteristic times.py`.
- Supporting calculations, where applicable: `Characteristic times.xlsx`.

## Academic context

Chemical Reaction Engineering, Universidad Nacional de Colombia, Facultad de Minas, 2025.

Report authors: Juan Andrés Aguiar García, Santiago Pérez Gélvez, Sebastián Rivera Rúa, and David Alejandro Villegas Castaño.

## References

- Park et al. (2014), *Modeling and optimization of the mixed reforming of methane: Maximizing CO₂ utilization for non-equilibrated reaction*, Fuel 115, 357–365. [Article](https://www.sciencedirect.com/science/article/pii/S0016236113006340).
- See the original report for the complete bibliography.
