import unittest

import verify


class TestPerfectCodeEdgeRepairBounds(unittest.TestCase):
    def test_theorem1_atlas_and_random(self) -> None:
        res = verify.verify_theorem1_atlas_and_random(seed=2026)
        self.assertEqual(res["atlas_triples"], 8491)
        self.assertEqual(res["conn_max"], {2: 1, 3: 2, 4: 3, 5: 3, 6: 4, 7: 5})
        self.assertGreaterEqual(res["atlas_eq_checked"], 30)
        self.assertGreaterEqual(res["rand_triples"], 2000)

    def test_theorem2_unbounded_spread(self) -> None:
        res = verify.verify_theorem2_spread()
        for t in (1, 2, 3):
            self.assertEqual(res[t]["n"], 5 * t + 4)
            self.assertEqual(res[t]["num_pcs"], 1 + 3 ** (t + 1))
            self.assertEqual(res[t]["R_min"], 2)
            self.assertEqual(res[t]["R_max"], 2 * t + 2)
            self.assertEqual(res[t]["spread"], 2 * t)

    def test_theorem3_non_repairable_regular_graphs(self) -> None:
        res = verify.verify_theorem3_regular()
        self.assertEqual(res[3]["num_pcs"], 2)
        self.assertGreaterEqual(res[3]["irreparable_edges"], 2)
        for d in range(4, 10):
            self.assertEqual(res[d]["n"], 2 * d + 2)
            self.assertEqual(res[d]["num_pcs"], 1)
            self.assertEqual(res[d]["irreparable_edges"], 2 * d)


if __name__ == "__main__":
    unittest.main()
