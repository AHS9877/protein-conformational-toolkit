# Protein Conformational Analysis Toolkit

![CI](https://github.com/AHS9877/protein-conformational-toolkit/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.12-blue)
![License](https://img.shields.io/badge/license-MIT-green)

A structural-bioinformatics toolkit for comparing multiple conformational
states of a protein — implemented from first principles (Kabsch
superposition, RMSD, contact maps, pore-radius profiling, PCA of a
conformational ensemble) rather than wrapping a black-box tool.

Motivated by ligand-gated ion channels that cycle through **closed → open →
desensitized** states, as characterized structurally for P2X receptors
(Hattori & Gouaux, 2012; Kasuya et al., 2017) — the subject of my MSc
dissertation, which used **AlphaFold3** to model P2X receptor conformational
states (published in *Journal of Proteins and Proteomics*, 2025).

## Methods implemented

| Method | What it does |
|---|---|
| **Kabsch algorithm** | Optimal rotation/translation superposition of two structures (from scratch via SVD) |
| **RMSD** (global + per-residue) | Quantifies structural deviation between states; per-residue RMSD flags the most mobile regions (candidate gating loops) |
| **Pore radius profile** | Minimum distance from the channel axis to backbone atoms, binned along the axis — a standard simplified proxy for tracking gate opening in ion-channel structures |
| **Contact maps + rewiring** | Residue-residue contact matrices per state, and their difference, to quantify how many contacts are gained/lost between states |
| **Conformational landscape (PCA)** | Projects all states into 2D to visualize the transition pathway |

## Why simulated structures?

`src/generate_conformations.py` builds a synthetic trimeric (3-subunit)
channel-like Cα backbone in three states, varying the pore radius to mimic a
closed→open→desensitized cycle — entirely offline and reproducible. **The
analysis code is structure-agnostic**: swap `load_structure()` for a
`Bio.PDB` parser call to run the identical toolkit on real PDB or AlphaFold
models (e.g. chicken P2X4 closed/open structures, PDB 4DW0/4DW1).

## Results

- Pairwise RMSD, per-residue RMSD table (`results/*.csv`)
- Pore radius profile across the three states (`results/pore_radius_profile.png`)
- Contact maps and closed→open contact rewiring (`results/contact_maps.png`)
- 2D conformational landscape (`results/conformational_landscape.png`)

## Usage

```bash
pip install -r requirements.txt
python src/generate_conformations.py   # generates data/
python src/analyze.py                  # runs the full analysis, writes results/
```

## Repository structure

```
├── src/
│   ├── generate_conformations.py   # synthetic multi-state channel structure generator
│   └── analyze.py                  # Kabsch, RMSD, pore profiling, contact maps, PCA
├── data/                           # generated Cα coordinates (git-ignored, regenerate via script)
├── results/                        # figures + tables
└── requirements.txt
```

## Author

Amirhossein Soltani — Bioinformatician / Computational Biologist.
MSc Bioinformatics, University of Leicester (dissertation: AlphaFold3
modelling of P2X receptor conformational states). Experience with AlphaFold3,
PyMOL, and molecular docking.
