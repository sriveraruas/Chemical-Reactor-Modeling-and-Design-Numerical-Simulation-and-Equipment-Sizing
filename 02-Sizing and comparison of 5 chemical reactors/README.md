# Module 02 — Reactor Sizing and Selection

## Overview

This comparative academic study evaluates five reactor configurations for dry methane reforming: a continuous stirred-tank reactor (CSTR), packed-bed reactor (PBR), plug-flow reactor (PFR), batch reactor, and membrane reactor.

## Engineering approach

The study uses a simplified single-reaction framework to compare reactor design equations and graphical sizing methods. Levenspiel plots provide a visual representation of the differences between ideal reactor configurations. The membrane case considers the conceptual effect of selective product removal.

## Findings

The packed-bed configuration was identified as the preferred option in the preliminary comparison. The study illustrates why reactor selection depends on the reaction model, flow configuration, and interpretation of catalyst-based kinetics. The subsequent module revisits the assumptions with a multireaction model.

<img width="648" height="528" alt="Captura de pantalla 2026-12-08 121454" src="https://github.com/user-attachments/assets/5784711c-49b8-4043-bd71-bc8490d83038" />

<img width="637" height="508" alt="image" src="https://github.com/user-attachments/assets/ae49fe37-e420-4e68-8156-3f0f752a4cbc" />


## Limitations

The comparison is preliminary. The report uses a global correction factor rather than a measured catalyst effectiveness factor and omits other reforming reactions. The PFR volume differs slightly between the narrative and summary table; the batch sizing and membrane balance require dimensional and modeling review before quantitative reuse.

## Computational files

The report names `CSTR.py`, `PBR.py`, `BATCH.py`, `Membrana.py`, and separate Levenspiel plotting scripts.

## Documentation and files

- Original academic report (Spanish): `Sizing and comparison of 5 chemical reactors.pdf`.
- Computational files: `Batch.py`, `CSTR.py`, `PBR.py`, `Membrane.py`, `L_Batch.py`, `L_CSTR.py`, `L_PBR.py`, `L.PFR.py`.

## Academic context

Chemical Reaction Engineering, Universidad Nacional de Colombia, Facultad de Minas, 2025.

Report authors: Juan Andrés Aguiar García, Santiago Pérez Gélvez, Sebastián Rivera Rúa, and David Alejandro Villegas Castaño.

## References

- Park et al. (2014), *Modeling and optimization of the mixed reforming of methane: Maximizing CO₂ utilization for non-equilibrated reaction*, Fuel 115, 357–365. [Article](https://www.sciencedirect.com/science/article/pii/S0016236113006340).
- See the original report for the complete bibliography.
