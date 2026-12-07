"""Tests for the pseudonym assignment and birth-date estimate in scripts/bv_build_tokens.py.

Run from the project root: python3 -m unittest tests/test_build_tokens.py
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import bv_build_tokens as bt


class AssignIdsTest(unittest.TestCase):
    def test_old_ids_kept_and_new_ids_follow(self):
        old = {101: "bv01", 102: "bv02", 103: "bv03"}
        ids = bt.assign_ids({101, 103, 205, 204}, old, [205, 103, 204, 101])
        self.assertEqual(ids, {101: "bv01", 103: "bv03", 205: "bv04", 204: "bv05"})

    def test_dropped_old_id_is_not_reused(self):
        # 103 (bv03) is no longer kept; the new child must not get bv03
        ids = bt.assign_ids({101, 204}, {101: "bv01", 103: "bv03"}, [204, 101])
        self.assertEqual(ids, {101: "bv01", 204: "bv04"})

    def test_no_old_key(self):
        self.assertEqual(bt.assign_ids({7, 8}, {}, [8, 7]), {8: "bv01", 7: "bv02"})


class BirthEstimateTest(unittest.TestCase):
    def test_offset_is_mean_gap_in_months(self):
        m = bt.DAYS_PER_MONTH
        # true ages 12.25 and 20.75 months, reported as 12 and 21
        self.assertAlmostEqual(bt.month_offset([(12.25 * m, 12), (20.75 * m, 21)]), 0.0)
        self.assertAlmostEqual(bt.month_offset([(12.5 * m, 12)]), 0.5)

    def test_estimate_recovers_birth_day(self):
        m = bt.DAYS_PER_MONTH
        birth = 738000
        # three administrations at true ages 12.4, 18.6 and 24.5 months, floored
        admins = [(birth + round(a * m), int(a)) for a in (12.4, 18.6, 24.5)]
        est = bt.estimate_birth_day(admins, 0.5)
        self.assertLessEqual(abs(est - birth), 3)   # median implied error is 0.0 months

    def test_estimate_is_median_not_mean(self):
        # one administration with a wrong age does not move the estimate
        admins = [(1000, 0), (1000, 0), (1000, 20)]
        self.assertEqual(bt.estimate_birth_day(admins, 0.0), 1000)

    def test_even_number_of_administrations(self):
        self.assertEqual(bt.estimate_birth_day([(1000, 0), (1010, 0)], 0.0), 1005)


if __name__ == "__main__":
    unittest.main()
