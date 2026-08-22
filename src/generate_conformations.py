"""
generate_conformations.py
--------------------------
Generates a synthetic multi-state protein backbone (Calpha trace) that
mimics a ligand-gated ion channel undergoing a closed -> open ->
desensitized conformational cycle -- the same three-state cycle
characterizing P2X receptor gating (Hattori & Gouaux, 2012; Kasuya et
al., 2017), which this repository's author modelled with AlphaFold3
during his MSc dissertation.

Three trimeric-channel-like Calpha traces are built directly (no
external structure files/network access needed), each as a distortion
of a shared reference scaffold, so the toolkit in `analyze.py` can be
demonstrated end-to-end offline. Swap `load_structure()` in analyze.py
for a real `Bio.PDB` parser call to run this on actual PDB/AlphaFold
models (e.g. 4DW0/4DW1/4DW0 chicken P2X4 closed/open states).
"""
import numpy as np
from pathlib import Path

RNG = np.random.default_rng(7)

N_SUBUNITS = 3          # P2X receptors are trimers
RES_PER_SUBUNIT = 60    # simplified backbone length per subunit
OUT_DIR = Path(__file__).resolve().parent.parent / "data"


def _helix_scaffold(n_res: int, radius: float, rise: float, twist: float, z0: float):
    """Build a simple alpha-helix-like Calpha backbone segment."""
    t = np.arange(n_res)
    x = radius * np.cos(twist * t)
    y = radius * np.sin(twist * t)
    z = z0 + rise * t
    return np.stack([x, y, z], axis=1)


def _build_subunit(angle_offset: float, gate_radius: float, z_shift: float):
    """One subunit = an outer TM1-like helix + an inner pore-lining TM2-like helix."""
    outer = _helix_scaffold(RES_PER_SUBUNIT // 2, radius=14.0, rise=1.5, twist=0.28, z0=0.0)
    inner = _helix_scaffold(RES_PER_SUBUNIT // 2, radius=gate_radius, rise=1.5, twist=0.28, z0=z_shift)

    rot = np.array([
        [np.cos(angle_offset), -np.sin(angle_offset), 0],
        [np.sin(angle_offset), np.cos(angle_offset), 0],
        [0, 0, 1],
    ])
    outer = outer @ rot.T
    inner = inner @ rot.T
    return np.vstack([outer, inner])


def build_state(gate_radius: float, noise: float = 0.4) -> np.ndarray:
    """gate_radius controls the pore diameter: smaller = more closed."""
    coords = []
    for i in range(N_SUBUNITS):
        angle = 2 * np.pi * i / N_SUBUNITS
        coords.append(_build_subunit(angle, gate_radius, z_shift=5.0))
    coords = np.vstack(coords)
    coords += RNG.normal(scale=noise, size=coords.shape)
    return coords


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    states = {
        "closed":       build_state(gate_radius=3.0),
        "open":         build_state(gate_radius=9.0),
        "desensitized": build_state(gate_radius=5.5),
    }

    for name, coords in states.items():
        np.savetxt(OUT_DIR / f"state_{name}.xyz", coords, header=f"{name} state CA trace", comments="")
        print(f"{name:14s}: {coords.shape[0]} CA atoms saved -> data/state_{name}.xyz")


if __name__ == "__main__":
    main()
