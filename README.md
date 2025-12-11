# Chem POS Visualizer

Interactive Plane-of-Symmetry (POS) Explorer and 3D Molecule Viewer

Chem POS Visualizer is a Streamlit-based application for analyzing molecular symmetry.
It allows users to assign real atoms to molecular frameworks and automatically detects:

- All planes of symmetry (POS)
- POS classification (through atoms, through bonds, axis-based)
- Reflection mapping pairs
- Atoms lying directly on symmetry planes

It also includes a 3D molecule viewer for standard molecules.

---

## Features

### POS Explorer

- Supported geometries:
  - Benzene ring (6 positions)
  - Trigonal planar (3 ligands around a central atom)
  - Linear (central atom with two ligands)
- Real atom constraint: only valid chemical elements can be selected.
- Full POS analysis:
  - Vertical planes detected via permutation symmetry
  - Horizontal plane (molecular plane) toggling
  - Classification of each plane
  - Reflection mapping pairs and fixed atoms displayed
- 3D visualization:
  - Atoms rendered as spheres
  - Bonds as lines
  - POS slices drawn as translucent planes
  - Camera and zoom fully interactive

### 3D Molecule Viewer

- Built-in structures:
  - Water (H2O)
  - Methane (CH4)
  - Carbon dioxide (CO2)
  - Benzene (C6H6)
- Clean Plotly 3D rendering
- Lone pairs shown where applicable

---

## Installation

Clone and install dependencies:

```bash
git clone https://github.com/<your-username>/<your-repo>.git
cd <your-repo>
pip install -r requirements.txt
```
