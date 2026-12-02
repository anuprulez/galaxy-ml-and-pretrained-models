"""Meaningful edge cases for response-derived labeling and Galaxy SQL equivalence."""
import sqlite3
import unittest

import numpy as np
import pandas as pd

from download_data import ROOT
from prepare_data import waterfall


class LabelingTests(unittest.TestCase):
    def test_linear_uses_median(self):
        rule, _, _ = waterfall([0.1, 0.2, 0.3, 0.4])
        self.assertEqual(rule['method'], 'median')
        self.assertAlmostEqual(rule['cutoff'], 0.25)

    def test_curved_uses_knee(self):
        rule, _, _ = waterfall([1.0, 0.99, 0.98, 0.97, 0.1, 0.09, 0.08, 0.07])
        self.assertEqual(rule['method'], 'waterfall_knee')
        self.assertIn(rule['cutoff'], [0.97, 0.1])

    def test_invalid_training_responses_fail(self):
        for values in [[1, 1, 1], [1, 2], [1, 2, np.nan], [1, 2, np.inf]]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                waterfall(values)

    def test_sql_matches_median_knee_ties_and_frozen_test(self):
        sql = (ROOT / 'galaxy_sql/06_waterfall_labels.sql').read_text()
        for values in [[0.1, 0.2, 0.3, 0.4], [1, .99, .98, .97, .1, .09, .08, .07],
                       [1, 1, 1, .2, .2, .1], [.8, .8, .6, .4, .2, .2]]:
            with self.subTest(values=values):
                rule, _, _ = waterfall(values)
                # Extreme test responses must not affect cutoff fitting.
                frame = pd.DataFrame({'sample_id': [f's{i}' for i in range(len(values)+2)],
                                      'AUC': values + [-10, 10], 'split': ['train']*len(values)+['test']*2})
                db = sqlite3.connect(':memory:')
                frame.to_sql('t1', db, index=False)
                result = pd.read_sql_query(sql, db)
                self.assertAlmostEqual(result.cutoff.iloc[0], rule['cutoff'])
                expected = frame.set_index('sample_id').loc[result.sample_id]
                np.testing.assert_array_equal(result.sensitive, expected.AUC <= rule['cutoff'])


if __name__ == '__main__':
    unittest.main()
