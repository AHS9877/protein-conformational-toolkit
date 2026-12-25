import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from analyze_real_p2x import (  # noqa: E402
    Structure,
    biological_trimer,
    contact_rewiring,
    kabsch_superpose,
    parse_biomt_matrices,
    rmsd,
    tm2_radial_profile,
)


class TestRealP2XAnalysis(unittest.TestCase):
    def test_kabsch_recovers_rotation_and_translation(self):
        target = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]]
        )
        rotation = np.array(
            [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
        )
        mobile = target @ rotation.T + np.array([5.0, -2.0, 7.0])
        aligned = kabsch_superpose(mobile, target)
        self.assertAlmostEqual(rmsd(aligned, target), 0.0, places=10)

    def test_parse_biomt_matrices(self):
        lines = [
            "REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000",
            "REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000",
            "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000",
            "REMARK 350   BIOMT1   2 -0.500000 -0.866025  0.000000       10.00000",
            "REMARK 350   BIOMT2   2  0.866025 -0.500000  0.000000       20.00000",
            "REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000",
        ]
        matrices = parse_biomt_matrices(lines)
        self.assertEqual(len(matrices), 2)
        np.testing.assert_allclose(matrices[1][:3, 3], [10.0, 20.0, 0.0])

    def test_tm2_radius_for_symmetric_trimer(self):
        # One residue at radius 6 Angstrom from the threefold axis.
        coords = np.array([[6.0, 0.0, 0.0]])
        rotations = []
        for angle in (0, 120, 240):
            theta = np.deg2rad(angle)
            matrix = np.eye(4)
            matrix[:3, :3] = [
                [np.cos(theta), -np.sin(theta), 0.0],
                [np.sin(theta), np.cos(theta), 0.0],
                [0.0, 0.0, 1.0],
            ]
            rotations.append(matrix)
        structure = Structure(
            pdb_id="TEST",
            residue_numbers=np.array([347]),
            residue_names=["ALA"],
            ca_coords=coords,
            biomt_matrices=rotations,
        )
        self.assertEqual(biological_trimer(structure)[347].shape, (3, 3))
        profile = tm2_radial_profile(structure)
        self.assertAlmostEqual(
            profile.loc[0, "mean_ca_radius_angstrom"], 6.0, places=10
        )

    def test_contact_rewiring_counts(self):
        residues = np.array([1, 5, 9, 13])
        closed = np.array(
            [[0.0, 0, 0], [3.0, 0, 0], [20.0, 0, 0], [23.0, 0, 0]]
        )
        open_state = np.array(
            [[0.0, 0, 0], [20.0, 0, 0], [3.0, 0, 0], [23.0, 0, 0]]
        )
        _, summary = contact_rewiring(residues, closed, open_state)
        self.assertEqual(summary["gained_in_open"], 2)
        self.assertEqual(summary["lost_in_open"], 2)


if __name__ == "__main__":
    unittest.main()
