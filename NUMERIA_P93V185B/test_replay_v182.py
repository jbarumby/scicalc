import gzip
from itertools import product
import unittest

from NUMERIA_P93V185B.replay_v182 import (
    SCALE, canonical_gzip, combine_endpoints, exact_center_gram, matrix_metrics,
)


class RealArchiveKernelTests(unittest.TestCase):
    def test_canonical_json_and_gzip(self):
        raw = canonical_gzip({"z": 2, "a": 1})
        self.assertEqual(raw, canonical_gzip({"a": 1, "z": 2}))
        self.assertEqual(gzip.decompress(raw), b'{"a":1,"z":2}\n')
        self.assertEqual(raw[9], 255)

    def test_endpoint_inverse_and_forward(self):
        prior = {"0_C": [[["-4", "-1"], ["2", "3"]]]}
        delta = {"0_C": [[["-8", "1"], ["-1", "3"]]]}
        combined = {"0_C": [[["-12", "0"], ["1", "6"]]]}
        self.assertEqual(combine_endpoints(prior, delta, 1), combined)
        self.assertEqual(combine_endpoints(combined, delta, -1), prior)

    def test_rejects_noncanonical_and_reversed_lattice(self):
        for pair in (["-0", "0"], ["2", "1"], [0, 1], "12"):
            with self.subTest(pair=pair), self.assertRaises(ArithmeticError):
                matrix_metrics([[pair]*50], 1)

    def test_exact_gram_encloses_signed_box_vertices(self):
        z = SCALE
        rows = [[(-z, 2*z), (z, 3*z)], [(-4*z, -2*z), (-z, 2*z)]]
        bounds = exact_center_gram(rows)
        for a,b,c,d in product(rows[0][0], rows[0][1], rows[1][0], rows[1][1]):
            gram = ((a*a+c*c, a*b+c*d), (a*b+c*d, b*b+d*d))
            for i,j in product(range(2), repeat=2):
                lo,hi = bounds[i][j]
                self.assertLessEqual(lo*z, gram[i][j])
                self.assertLessEqual(gram[i][j], hi*z)
