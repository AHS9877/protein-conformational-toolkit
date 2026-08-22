"""
analyze.py
----------
A structural-bioinformatics toolkit for comparing multiple conformational
states of a protein (e.g. closed / open / desensitized states of a
ligand-gated ion channel such as a P2X receptor, or any multi-state
AlphaFold/cryo-EM ensemble).

Implements from first principles:
    1. Kabsch algorithm for optimal structural superposition
    2. Pairwise and per-residue RMSD between conformational states
    3. Pore/cavity radius profile along the channel axis
       (a simplified proxy for gate opening, as used in ion-channel
       structural biology to track closed -> open transitions)
    4. Residue-residue contact maps + contact-map difference (rewiring
       between states)
    5. PCA of the conformational ensemble to visualize the transition
       pathway in a low-dimensional "conformational landscape"

Run with: python src/analyze.py
Outputs land in results/ (figures + tables).
"""
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"
STATE_NAMES = ["closed", "open", "desensitized"]


def load_structure(name: str) -> np.ndarray:
    return np.loadtxt(DATA_DIR / f"state_{name}.xyz", skiprows=1)


def kabsch_superpose(mobile: np.ndarray, target: np.ndarray):
    """Optimal rotation+translation of `mobile` onto `target` (Kabsch algorithm)."""
    mobile_c = mobile - mobile.mean(axis=0)
    target_c = target - target.mean(axis=0)

    H = mobile_c.T @ target_c
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T

    mobile_aligned = (R @ mobile_c.T).T + target_c.mean(axis=0)
    return mobile_aligned, R


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def per_residue_rmsd(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.sqrt(np.sum((a - b) ** 2, axis=1))


def pore_radius_profile(coords: np.ndarray, n_bins: int = 20) -> pd.DataFrame:
    """Approximate pore radius as the min distance from the channel (z) axis
    to any backbone atom, binned along z -- a common simplified proxy for
    tracking gate opening in ion-channel structures."""
    center_xy = coords[:, :2].mean(axis=0)
    radial_dist = np.sqrt(((coords[:, :2] - center_xy) ** 2).sum(axis=1))
    z = coords[:, 2]
    bins = np.linspace(z.min(), z.max(), n_bins + 1)
    bin_idx = np.digitize(z, bins) - 1
    profile = []
    for b in range(n_bins):
        mask = bin_idx == b
        if mask.sum() == 0:
            continue
        profile.append({"z_bin_center": (bins[b] + bins[b + 1]) / 2, "min_radius": radial_dist[mask].min()})
    return pd.DataFrame(profile)


def contact_map(coords: np.ndarray, cutoff: float = 8.0) -> np.ndarray:
    d = cdist(coords, coords)
    return (d < cutoff).astype(int)


def main():
    RESULTS_DIR.mkdir(exist_ok=True)
    structures = {name: load_structure(name) for name in STATE_NAMES}

    print("=" * 60)
    print("STEP 1/5: Pairwise RMSD after Kabsch superposition")
    rmsd_table = pd.DataFrame(index=STATE_NAMES, columns=STATE_NAMES, dtype=float)
    for a, b in combinations(STATE_NAMES, 2):
        aligned, _ = kabsch_superpose(structures[a], structures[b])
        r = rmsd(aligned, structures[b])
        rmsd_table.loc[a, b] = r
        rmsd_table.loc[b, a] = r
        print(f"  RMSD({a:14s}, {b:14s}) = {r:6.2f} A")
    for name in STATE_NAMES:
        rmsd_table.loc[name, name] = 0.0
    rmsd_table.to_csv(RESULTS_DIR / "pairwise_rmsd.csv")

    print("\nSTEP 2/5: Per-residue RMSD (closed vs open) -- flags mobile regions")
    aligned_open, _ = kabsch_superpose(structures["closed"], structures["open"])
    per_res = per_residue_rmsd(aligned_open, structures["open"])
    pd.DataFrame({"residue_index": np.arange(len(per_res)), "rmsd": per_res}) \
        .to_csv(RESULTS_DIR / "per_residue_rmsd_closed_vs_open.csv", index=False)
    print(f"  Most mobile residue (largest displacement): index {int(np.argmax(per_res))} "
          f"(RMSD={per_res.max():.2f} A) -- candidate gating-loop residue")

    print("\nSTEP 3/5: Pore radius profile per state (gate-opening proxy)")
    fig, ax = plt.subplots(figsize=(7, 5))
    for name in STATE_NAMES:
        prof = pore_radius_profile(structures[name])
        ax.plot(prof["z_bin_center"], prof["min_radius"], marker="o", label=name, markersize=3)
    ax.set_xlabel("Position along channel axis (A)")
    ax.set_ylabel("Minimum pore radius (A)")
    ax.set_title("Pore radius profile across conformational states")
    ax.legend()
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "pore_radius_profile.png", dpi=150)
    plt.close()
    print(f"  Saved: {RESULTS_DIR / 'pore_radius_profile.png'}")

    print("\nSTEP 4/5: Contact maps + contact rewiring (closed vs open)")
    cm_closed = contact_map(structures["closed"])
    cm_open = contact_map(structures["open"])
    diff = cm_open.astype(int) - cm_closed.astype(int)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    axes[0].imshow(cm_closed, cmap="Greys"); axes[0].set_title("Closed state contacts")
    axes[1].imshow(cm_open, cmap="Greys"); axes[1].set_title("Open state contacts")
    im = axes[2].imshow(diff, cmap="RdBu_r", vmin=-1, vmax=1)
    axes[2].set_title("Contact rewiring (open - closed)")
    plt.colorbar(im, ax=axes[2], fraction=0.046)
    for a in axes:
        a.set_xlabel("residue index"); a.set_ylabel("residue index")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "contact_maps.png", dpi=150)
    plt.close()
    n_gained = int((diff == 1).sum() / 2)
    n_lost = int((diff == -1).sum() / 2)
    print(f"  Contacts gained going closed->open: {n_gained}, lost: {n_lost}")
    print(f"  Saved: {RESULTS_DIR / 'contact_maps.png'}")

    print("\nSTEP 5/5: Conformational landscape (PCA over all states' coordinates)")
    stacked = np.vstack([structures[n].flatten() for n in STATE_NAMES])
    pca = PCA(n_components=2)
    proj = pca.fit_transform(stacked)
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(proj[:, 0], proj[:, 1], s=120, c=["#1f77b4", "#2ca02c", "#d62728"])
    for i, name in enumerate(STATE_NAMES):
        ax.annotate(name, (proj[i, 0], proj[i, 1]), xytext=(6, 6), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    ax.set_title("Conformational landscape: closed -> open -> desensitized")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "conformational_landscape.png", dpi=150)
    plt.close()
    print(f"  Saved: {RESULTS_DIR / 'conformational_landscape.png'}")

    print("=" * 60)
    print("Analysis complete. See results/ for all outputs.")


if __name__ == "__main__":
    main()
