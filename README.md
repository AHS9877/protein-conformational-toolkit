# Protein Conformational Analysis Toolkit

![CI](https://github.com/AHS9877/protein-conformational-toolkit/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.12-blue)
![License](https://img.shields.io/badge/license-MIT-green)

A structural-bioinformatics toolkit for comparing protein conformational
states, implemented from first principles: Kabsch superposition, global and
per-residue RMSD, contact rewiring, pore-lining geometry and PCA of a
conformational ensemble.

The flagship analysis uses **real experimental structures** of the zebrafish
P2X4 ATP-gated ion channel:

| State | PDB | Resolution | Description |
|---|---:|---:|---|
| Closed, apo | [4DW0](https://www.rcsb.org/structure/4DW0) | 2.9 Å | Ligand-free closed channel |
| Open, ATP-bound | [4DW1](https://www.rcsb.org/structure/4DW1) | 2.8 Å | ATP-bound open channel |

Source: Hattori & Gouaux, “Molecular mechanism of ATP binding and ion
channel activation in P2X receptors”, *Nature* 485, 207–212 (2012),
[doi:10.1038/nature11010](https://doi.org/10.1038/nature11010).

This project complements my MSc dissertation and first-author publication on
AlphaFold3 modelling of P2X receptor conformational states
(*Journal of Proteins and Proteomics*, 2025).

## Real-data P2X4 analysis

`src/analyze_real_p2x.py` downloads 4DW0 and 4DW1 from RCSB PDB, parses chain-A
Cα atoms, reconstructs the biological trimer from the deposited REMARK 350
BIOMT operators, and compares the two experimental endpoints.

### Key results

Across **324 Cα residues modelled in both structures**:

- **Cα RMSD after Kabsch superposition: 1.81 Å**
- Median per-residue Cα displacement: **0.89 Å**
- Asp59 intersubunit Cα separation increases from **15.02 Å** in the closed
  apo state to **25.47 Å** in the ATP-bound open state, reproducing the
  extracellular-vestibule expansion reported by Hattori & Gouaux.
- At the Ala347 gate, mean Cα distance from the local threefold axis increases
  from **3.29 Å** to **6.44 Å**.
- Non-local Cα contacts (8 Å cutoff, sequence separation ≥ 4): **730 retained,
  50 gained and 54 lost** on going from closed to open.

Pore-lining TM2 geometry:

| Residue | Closed Cα radius (Å) | Open Cα radius (Å) | Change (Å) |
|---:|---:|---:|---:|
| Leu340 | 4.85 | 11.38 | +6.53 |
| Ala344 | 3.49 | 7.39 | +3.90 |
| Ala347 | 3.29 | 6.44 | +3.14 |
| Leu351 | 9.75 | 7.62 | −2.13 |
| Ile355 | 15.66 | 9.60 | −6.06 |

The non-uniform changes are expected: TM2 does not simply translate outward.
It tilts and rotates, expanding the extracellular/gate region while the
intracellular end moves closer to the axis.

![Real P2X4 conformational change](results/real_p2x4/real_p2x4_conformational_change.png)

![Real P2X4 contact rewiring](results/real_p2x4/real_p2x4_contact_rewiring.png)

Machine-readable outputs:

- [`results/real_p2x4/summary.json`](results/real_p2x4/summary.json)
- [`results/real_p2x4/per_residue_ca_displacement.csv`](results/real_p2x4/per_residue_ca_displacement.csv)
- [`results/real_p2x4/tm2_radial_profile.csv`](results/real_p2x4/tm2_radial_profile.csv)

### Interpretation limits

- This is Cα geometry. It does not calculate side-chain or
  solvent-accessible pore radius; a HOLE-style calculation would be needed for
  that claim.
- TM2 radius is measured from the centroid of the three symmetry-related Cα
  atoms and is a geometric proxy for expansion.
- Two crystal structures are static endpoints. They do not establish a
  transition pathway, intermediate states or kinetics.
- The largest displacements include flexible termini and loops, so they should
  not automatically be interpreted as gating residues.

## Synthetic sanity check

The original synthetic workflow remains available as a controlled test of the
methods. `src/generate_conformations.py` builds a trimeric channel-like Cα
backbone in closed, open and desensitized states, and `src/analyze.py` runs
Kabsch superposition, RMSD, pore profiling, contact maps and PCA.

Synthetic results validate implementation behaviour only. They are not
presented as biological evidence; the P2X4 analysis above is the real-data
demonstration.

## Usage

```bash
pip install -r requirements.txt

# Real experimental P2X4 structures (downloads 4DW0/4DW1 from RCSB PDB)
python src/analyze_real_p2x.py

# Synthetic sanity check
python src/generate_conformations.py
python src/analyze.py

# Unit tests
python -m unittest discover -s tests -v
```

Downloaded PDB files are cached under `data/pdb/` and are not redistributed in
this repository.

## Repository structure

```text
├── src/
│   ├── analyze_real_p2x.py       # Real 4DW0/4DW1 P2X4 analysis
│   ├── generate_conformations.py # Synthetic multi-state generator
│   └── analyze.py                # Synthetic-state analysis
├── tests/
│   └── test_analyze_real_p2x.py  # Kabsch, BIOMT, trimer and contact tests
├── results/
│   └── real_p2x4/                # Real-data figures, tables and summary
├── CITATION.cff
└── requirements.txt
```

## Author

**Amirhossein Soltani** — computational biologist / bioinformatician.  
MSc Bioinformatics, University of Leicester. Research interests: structural
bioinformatics, protein conformational dynamics, genomics and machine
learning.
