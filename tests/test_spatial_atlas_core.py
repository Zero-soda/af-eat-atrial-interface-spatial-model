import unittest

import numpy as np
import pandas as pd

from scripts.spatial_atlas_core import score_equal_weight_modules, select_frozen_modules


class SpatialAtlasCoreTests(unittest.TestCase):
    def test_equal_weight_scores_are_zscored_within_section(self):
        expression = pd.DataFrame(
            {
                "G1": [1.0, 3.0, 10.0, 14.0],
                "G2": [2.0, 4.0, 20.0, 24.0],
                "G3": [5.0, 5.0, 7.0, 7.0],
            },
            index=["a1", "a2", "b1", "b2"],
        )
        sections = pd.Series(["A", "A", "B", "B"], index=expression.index)

        scores, coverage = score_equal_weight_modules(
            expression,
            sections,
            {"axis": ["G1", "G2", "MISSING"]},
        )

        np.testing.assert_allclose(scores["axis"].to_numpy(), [-1.0, 1.0, -1.0, 1.0])
        self.assertEqual(coverage.loc[0, "n_present"], 2)
        self.assertEqual(coverage.loc[0, "n_requested"], 3)
        self.assertEqual(coverage.loc[0, "missing_genes"], "MISSING")

    def test_frozen_module_selection_uses_specificity_and_detection(self):
        stats = pd.DataFrame(
            [
                {"axis": "fibrotic", "gene": "A", "specificity": 2.0, "detected_samples": 7},
                {"axis": "fibrotic", "gene": "B", "specificity": 1.5, "detected_samples": 6},
                {"axis": "fibrotic", "gene": "C", "specificity": 3.0, "detected_samples": 2},
                {"axis": "fibrotic", "gene": "D", "specificity": -0.1, "detected_samples": 7},
            ]
        )

        selected = select_frozen_modules(
            stats,
            minimum_detected_samples=4,
            minimum_specificity=0.0,
            maximum_genes_per_axis=2,
        )

        self.assertEqual(selected, {"fibrotic": ["A", "B"]})


if __name__ == "__main__":
    unittest.main()
