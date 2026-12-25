"""Real-data analysis of zebrafish P2X4 closed and ATP-bound open states.

Structures (Hattori & Gouaux, Nature 2012):
    - 4DW0: apo, closed state, 2.9 Angstrom
    - 4DW1: ATP-bound, open state, 2.8 Angstrom

The script downloads the deposited PDB files from RCSB PDB, reconstructs the
biological trimer from the REMARK 350 BIOMT operators, and quantifies:
    1. C-alpha RMSD after Kabsch superposition of the common residues
    2. Per-residue C-alpha displacement, including the most mobile residues
    3. Radial expansion of the pore-lining TM2 helix (residues 335-359)
    4. C-alpha contact rewiring between the closed and open states

Outputs are written to results/real_p2x4/. Downloaded structures are cached in
data/pdb/ and are not redistributed with this repository.
"""

from __future__ import annotations

import argparse
import json
import re
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA_DIR = ROOT / "data" / "pdb"
DEFAULT_RESULTS_DIR = ROOT / "results" / "real_p2x4"
RCSB_DOWNLOAD = "https://files.rcsb.org/download/{pdb_id}.pdb"

STATES = {
    "closed_apo": "4DW0",
    "open_atp_bound": "4DW1",
}
TM2_RANGE = (335, 356)
GATE_RESIDUES = (347, 351)
PORE_LINING_RESIDUES = (340, 344, 347, 351, 355)


@dataclass
class Structure:
    pdb_id: str
    residue_numbers: np.ndarray
    residue_names: list[str]
    ca_coords: np.ndarray
    biomt_matrices: list[np.ndarray]


def download_pdb(pdb_id: str, data_dir: Path) -> Path:
    """Download a PDB file from RCSB PDB unless it is already cached."""
    data_dir.mkdir(parents=True, exist_ok=True)
    path = data_dir / f"{pdb_id}.pdb"
    if not path.exists():
        url = RCSB_DOWNLOAD.format(pdb_id=pdb_id)
        with urllib.request.urlopen(url, timeout=60) as response:
            path.write_bytes(response.read())
    return path


def parse_biomt_matrices(lines: list[str]) -> list[np.ndarray]:
    """Parse REMARK 350 BIOMT operators into 4x4 homogeneous matrices."""
    rows: dict[int, dict[int, list[float]]] = {}
    pattern = re.compile(
        r"^REMARK 350\s+BIOMT([123])\s+(\d+)\s+"
        r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)"
    )
    for line in lines:
        match = pattern.match(line)
        if match:
            row, operator = int(match.group(1)), int(match.group(2))
            rows.setdefault(operator, {})[row] = [
                float(match.group(i)) for i in range(3, 7)
            ]

    matrices = []
    for operator in sorted(rows):
        if set(rows[operator]) != {1, 2, 3}:
            continue
        matrix = np.eye(4)
        for row in (1, 2, 3):
            matrix[row - 1, :] = rows[operator][row]
        matrices.append(matrix)
    return matrices or [np.eye(4)]


def parse_chain_a_ca(path: Path, pdb_id: str) -> Structure:
    """Parse chain-A C-alpha atoms and biological-assembly operators."""
    lines = path.read_text(errors="replace").splitlines()
    residues: dict[int, tuple[str, np.ndarray]] = {}

    for line in lines:
        if not line.startswith("ATOM"):
            continue
        atom_name = line[12:16].strip()
        chain_id = line[21].strip()
        if atom_name != "CA" or chain_id != "A":
            continue
        residue_number = int(line[22:26])
        residue_name = line[17:20].strip()
        coords = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        )
        # Keep the first alternate location if duplicates are present.
        residues.setdefault(residue_number, (residue_name, coords))

    if not residues:
        raise ValueError(f"No chain-A C-alpha atoms found in {path}")

    residue_numbers = np.array(sorted(residues), dtype=int)
    return Structure(
        pdb_id=pdb_id,
        residue_numbers=residue_numbers,
        residue_names=[residues[n][0] for n in residue_numbers],
        ca_coords=np.vstack([residues[n][1] for n in residue_numbers]),
        biomt_matrices=parse_biomt_matrices(lines),
    )


def kabsch_superpose(mobile: np.ndarray, target: np.ndarray) -> np.ndarray:
    """Return `mobile` optimally superposed onto `target`."""
    if mobile.shape != target.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError("mobile and target must both have shape (n, 3)")

    mobile_centred = mobile - mobile.mean(axis=0)
    target_centred = target - target.mean(axis=0)
    covariance = mobile_centred.T @ target_centred
    u, _, vt = np.linalg.svd(covariance)
    correction = np.diag([1.0, 1.0, np.sign(np.linalg.det(vt.T @ u.T))])
    rotation = vt.T @ correction @ u.T
    return mobile_centred @ rotation.T + target.mean(axis=0)


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def common_residue_view(
    closed: Structure, open_state: Structure
) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
    closed_map = {
        int(n): (name, coord)
        for n, name, coord in zip(
            closed.residue_numbers, closed.residue_names, closed.ca_coords
        )
    }
    open_map = {
        int(n): (name, coord)
        for n, name, coord in zip(
            open_state.residue_numbers, open_state.residue_names, open_state.ca_coords
        )
    }
    common = np.array(sorted(set(closed_map) & set(open_map)), dtype=int)
    names = [closed_map[int(n)][0] for n in common]
    closed_coords = np.vstack([closed_map[int(n)][1] for n in common])
    open_coords = np.vstack([open_map[int(n)][1] for n in common])
    return common, names, closed_coords, open_coords


def biological_trimer(structure: Structure) -> dict[int, np.ndarray]:
    """Apply BIOMT operators and return residue -> 3 subunit C-alpha coords."""
    homogeneous = np.hstack(
        [structure.ca_coords, np.ones((len(structure.ca_coords), 1))]
    )
    transformed = [
        (matrix @ homogeneous.T).T[:, :3] for matrix in structure.biomt_matrices
    ]
    if len(transformed) != 3:
        raise ValueError(
            f"Expected 3 biological-assembly operators for {structure.pdb_id}, "
            f"found {len(transformed)}"
        )
    return {
        int(residue): np.vstack([coords[i] for coords in transformed])
        for i, residue in enumerate(structure.residue_numbers)
    }


def tm2_radial_profile(structure: Structure) -> pd.DataFrame:
    """Mean C-alpha distance from the local threefold axis across TM2.

    For each residue, the centroid of the three symmetry-related C-alpha atoms
    approximates the channel axis at that height. This is a geometric proxy for
    pore expansion, not a solvent-accessible pore-radius calculation.
    """
    trimer = biological_trimer(structure)
    rows = []
    for residue in range(TM2_RANGE[0], TM2_RANGE[1] + 1):
        if residue not in trimer:
            continue
        coords = trimer[residue]
        axis_point = coords.mean(axis=0)
        radii = np.linalg.norm(coords - axis_point, axis=1)
        rows.append(
            {
                "residue": residue,
                "mean_ca_radius_angstrom": float(radii.mean()),
                "sd_ca_radius_angstrom": float(radii.std(ddof=0)),
            }
        )
    return pd.DataFrame(rows)


def contact_rewiring(
    residue_numbers: np.ndarray,
    closed_coords: np.ndarray,
    open_coords: np.ndarray,
    cutoff: float = 8.0,
    min_sequence_separation: int = 4,
) -> tuple[np.ndarray, dict[str, int]]:
    """Compare non-local C-alpha contacts between two aligned states."""
    closed_contacts = cdist(closed_coords, closed_coords) < cutoff
    open_contacts = cdist(open_coords, open_coords) < cutoff
    sequence_separation = np.abs(
        residue_numbers[:, None] - residue_numbers[None, :]
    )
    eligible = sequence_separation >= min_sequence_separation
    np.fill_diagonal(eligible, False)

    difference = np.zeros_like(closed_contacts, dtype=int)
    difference[eligible & open_contacts & ~closed_contacts] = 1
    difference[eligible & closed_contacts & ~open_contacts] = -1

    summary = {
        "closed_contacts": int((eligible & closed_contacts).sum() // 2),
        "open_contacts": int((eligible & open_contacts).sum() // 2),
        "gained_in_open": int((difference == 1).sum() // 2),
        "lost_in_open": int((difference == -1).sum() // 2),
        "retained": int((eligible & closed_contacts & open_contacts).sum() // 2),
    }
    return difference, summary


def make_figures(
    displacement: pd.DataFrame,
    tm2: pd.DataFrame,
    residue_numbers: np.ndarray,
    contact_difference: np.ndarray,
    results_dir: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    axes[0].plot(
        displacement["residue"],
        displacement["ca_displacement_angstrom"],
        color="#24527a",
        linewidth=1.4,
    )
    axes[0].axvspan(*TM2_RANGE, color="#d95f02", alpha=0.14, label="TM2")
    for residue in GATE_RESIDUES:
        axes[0].axvline(residue, color="#d95f02", linestyle="--", linewidth=1)
    axes[0].set_xlabel("Residue number")
    axes[0].set_ylabel("C-alpha displacement (Angstrom)")
    axes[0].set_title("Closed apo (4DW0) to ATP-bound open (4DW1)")
    axes[0].legend(frameon=False)

    pore_lining = tm2[tm2["residue"].isin(PORE_LINING_RESIDUES)]
    axes[1].plot(
        pore_lining["residue"],
        pore_lining["closed_mean_ca_radius_angstrom"],
        marker="o",
        markersize=3,
        label="Closed apo (4DW0)",
        color="#24527a",
    )
    axes[1].plot(
        pore_lining["residue"],
        pore_lining["open_mean_ca_radius_angstrom"],
        marker="o",
        markersize=3,
        label="ATP-bound open (4DW1)",
        color="#c0392b",
    )
    for residue in GATE_RESIDUES:
        axes[1].axvline(residue, color="grey", linestyle="--", linewidth=1)
    axes[1].set_xlabel("Pore-lining TM2 residue")
    axes[1].set_xticks(PORE_LINING_RESIDUES)
    axes[1].set_ylabel("Mean C-alpha radius from axis (Angstrom)")
    axes[1].set_title("Pore-lining TM2 radial geometry")
    axes[1].legend(frameon=False)

    fig.tight_layout()
    fig.savefig(results_dir / "real_p2x4_conformational_change.png", dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    image = ax.imshow(
        contact_difference,
        cmap="RdBu_r",
        vmin=-1,
        vmax=1,
        extent=[
            residue_numbers.min(),
            residue_numbers.max(),
            residue_numbers.max(),
            residue_numbers.min(),
        ],
        aspect="auto",
        interpolation="nearest",
    )
    ax.set_xlabel("Residue number")
    ax.set_ylabel("Residue number")
    ax.set_title("Contact rewiring: gained in open (+1), lost in open (-1)")
    fig.colorbar(image, ax=ax, ticks=[-1, 0, 1], shrink=0.85)
    fig.tight_layout()
    fig.savefig(results_dir / "real_p2x4_contact_rewiring.png", dpi=200)
    plt.close(fig)


def intersubunit_ca_distance(structure: Structure, residue: int) -> float:
    """Mean pairwise C-alpha distance between the three subunits."""
    coords = biological_trimer(structure)[residue]
    distances = [
        np.linalg.norm(coords[i] - coords[j])
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    return float(np.mean(distances))


def analyse(data_dir: Path, results_dir: Path) -> dict:
    structures = {}
    for state, pdb_id in STATES.items():
        path = download_pdb(pdb_id, data_dir)
        structures[state] = parse_chain_a_ca(path, pdb_id)

    closed = structures["closed_apo"]
    open_state = structures["open_atp_bound"]
    residues, names, closed_coords, open_coords = common_residue_view(
        closed, open_state
    )
    closed_aligned = kabsch_superpose(closed_coords, open_coords)
    displacements = np.linalg.norm(closed_aligned - open_coords, axis=1)

    displacement = pd.DataFrame(
        {
            "residue": residues,
            "residue_name": names,
            "ca_displacement_angstrom": displacements,
        }
    ).sort_values("residue")

    closed_tm2 = tm2_radial_profile(closed).rename(
        columns={
            "mean_ca_radius_angstrom": "closed_mean_ca_radius_angstrom",
            "sd_ca_radius_angstrom": "closed_sd_ca_radius_angstrom",
        }
    )
    open_tm2 = tm2_radial_profile(open_state).rename(
        columns={
            "mean_ca_radius_angstrom": "open_mean_ca_radius_angstrom",
            "sd_ca_radius_angstrom": "open_sd_ca_radius_angstrom",
        }
    )
    tm2 = closed_tm2.merge(open_tm2, on="residue", how="inner")
    tm2["radius_change_open_minus_closed_angstrom"] = (
        tm2["open_mean_ca_radius_angstrom"]
        - tm2["closed_mean_ca_radius_angstrom"]
    )

    contact_difference, contact_summary = contact_rewiring(
        residues, closed_aligned, open_coords
    )

    results_dir.mkdir(parents=True, exist_ok=True)
    displacement.to_csv(
        results_dir / "per_residue_ca_displacement.csv", index=False
    )
    tm2.to_csv(results_dir / "tm2_radial_profile.csv", index=False)
    make_figures(displacement, tm2, residues, contact_difference, results_dir)

    top_mobile = displacement.nlargest(10, "ca_displacement_angstrom")
    gate_rows = tm2[tm2["residue"].isin(GATE_RESIDUES)]
    summary = {
        "structures": {
            "closed_apo": {
                "pdb_id": "4DW0",
                "description": "Zebrafish P2X4, apo closed state",
                "resolution_angstrom": 2.9,
                "modelled_chain_a_ca_residues": int(len(closed.residue_numbers)),
            },
            "open_atp_bound": {
                "pdb_id": "4DW1",
                "description": "Zebrafish P2X4, ATP-bound open state",
                "resolution_angstrom": 2.8,
                "modelled_chain_a_ca_residues": int(
                    len(open_state.residue_numbers)
                ),
            },
        },
        "common_ca_residues": int(len(residues)),
        "ca_rmsd_after_kabsch_angstrom": rmsd(closed_aligned, open_coords),
        "median_ca_displacement_angstrom": float(np.median(displacements)),
        "maximum_ca_displacement_angstrom": float(displacements.max()),
        "most_mobile_residues": [
            {
                "residue": int(row.residue),
                "residue_name": row.residue_name,
                "ca_displacement_angstrom": float(
                    row.ca_displacement_angstrom
                ),
            }
            for row in top_mobile.itertuples()
        ],
        "asp59_intersubunit_ca_distance_angstrom": {
            "closed_apo": intersubunit_ca_distance(closed, 59),
            "open_atp_bound": intersubunit_ca_distance(open_state, 59),
            "change_open_minus_closed": intersubunit_ca_distance(open_state, 59)
            - intersubunit_ca_distance(closed, 59),
        },
        "pore_lining_residue_radii": [
            {
                "residue": int(row.residue),
                "closed_mean_ca_radius_angstrom": float(
                    row.closed_mean_ca_radius_angstrom
                ),
                "open_mean_ca_radius_angstrom": float(
                    row.open_mean_ca_radius_angstrom
                ),
                "change_angstrom": float(
                    row.radius_change_open_minus_closed_angstrom
                ),
            }
            for row in tm2[tm2["residue"].isin(PORE_LINING_RESIDUES)].itertuples()
        ],
        "gate_residue_radii": [
            {
                "residue": int(row.residue),
                "closed_mean_ca_radius_angstrom": float(
                    row.closed_mean_ca_radius_angstrom
                ),
                "open_mean_ca_radius_angstrom": float(
                    row.open_mean_ca_radius_angstrom
                ),
                "change_angstrom": float(
                    row.radius_change_open_minus_closed_angstrom
                ),
            }
            for row in gate_rows.itertuples()
        ],
        "contacts_ca_cutoff_8_angstrom_min_sequence_separation_4": contact_summary,
        "interpretation_limits": [
            "C-alpha geometry only; side-chain and solvent-accessible pore radii are not calculated.",
            "The TM2 radius is measured to the local threefold axis and is a proxy for expansion, not a HOLE pore profile.",
            "Crystal structures are static endpoints and do not establish a transition pathway or kinetics.",
        ],
    }
    (results_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    args = parser.parse_args()

    summary = analyse(args.data_dir, args.results_dir)
    print(json.dumps(summary, indent=2))
    print(f"\nResults written to {args.results_dir}")


if __name__ == "__main__":
    main()
