import unittest
from fractions import Fraction

from flint import arb, arb_mat

from measure_replay import replay
from projector_transport import debit_difference, row_floor, transported_projector


class V115MeasureAndTransportTests(unittest.TestCase):
    def test_authenticated_measure_and_nodal_moments(self):
        record = replay()
        self.assertEqual(record["node_count_per_block"], 64)
        self.assertEqual(record["eta_exact"], "1/16")
        self.assertTrue(record["positive_piecewise_constant_density"])
        self.assertEqual([x["block"] for x in record["blocks"]], [68, 175, 424])
        self.assertTrue(all(x["pointwise_parent_dominance"] for x in record["blocks"]))

    def test_projector_transport_and_eta_debit_difference(self):
        U = arb_mat(6, 2, [arb(0), arb(0), arb(0), arb(0), arb(0), arb(0),
                           arb(0), arb(0), arb(1), arb(0), arb(0), arb(1)])
        record2 = transported_projector(U, 2)
        record4 = transported_projector(U, 4)
        p2, p4 = record2["projector"], record4["projector"]
        # Ranges are nested: P2 H + U is contained in P4 H + U.
        self.assertEqual(p2 * p2, p2)
        self.assertEqual(p4 * p4, p4)
        self.assertEqual(p2 * p4, p2)
        self.assertEqual(record2["eta_exact"], record4["eta_exact"])
        D = arb_mat([[1, 0, 0, 0, 0, 0],
                     [0, 2, 0, 0, 0, 0],
                     [0, 0, 3, 0, 0, 0],
                     [0, 0, 0, 4, 0, 0],
                     [0, 0, 0, 0, 5, 0],
                     [0, 0, 0, 0, 0, 6]])
        diff = debit_difference(D, p2, p4)
        self.assertEqual(diff[2, 2], 144)
        self.assertEqual(diff[3, 3], 256)
        self.assertEqual(row_floor(diff), 0)
        with self.assertRaises(ValueError):
            debit_difference(D, p2, p4, Fraction(1, 8))

    def test_residual_gram_must_have_strict_positive_floor(self):
        U = arb_mat(4, 1, [0, 0, 1, 0])
        result = transported_projector(U, 2)
        self.assertEqual(result["residual_floor"], 1)


if __name__ == "__main__":
    unittest.main()
