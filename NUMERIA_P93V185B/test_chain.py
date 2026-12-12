import unittest
from itertools import product

from NUMERIA_P93V183.consolidate import read_receipt
from NUMERIA_P93V185B.chain import outward, project_coordinate, require_encloses, verify_additions
from NUMERIA_P93V185B.compare_cross import S, integer_cross, scaled_integer


def receipt(panels, center):
    blocks = {
        parity: {"C": [[[center, center]]], "D": [[[center, center]]]}
        for parity in ("even", "odd")
    }
    record = {"lattice_bits": 768, "coordinates": "diag(R,I)",
              "context_sha256": "c"*64, "blocks": blocks, "panels": panels}
    return read_receipt(record, old_modes=1, new_modes=1)


class TransitionTests(unittest.TestCase):
    def test_negative_fraction_rounds_outward(self):
        self.assertEqual(outward(-1, -1, 1 << 800), (-1, 0))
        with self.assertRaisesRegex(ValueError, "endpoint scaling"):
            outward(-1, -1, 7.0)

    def test_signed_hull_equals_exhaustive_vertices(self):
        for coefficients in product((-3, 0, 4), repeat=4):
            intervals = ((-7, 2), (2, 3), (-8, -2), (0, 9))
            values = [sum(c*x for c, x in zip(coefficients, vertex, strict=True))
                      for vertex in product(*intervals)]
            self.assertEqual(project_coordinate(coefficients, intervals, 7),
                             outward(min(values), max(values), 7))

    def test_rejects_missing_radius(self):
        with self.assertRaisesRegex(ValueError, "excludes"):
            require_encloses((1, 4), (0, 4))

    def test_40_additions_and_tampered_endpoint(self):
        rows = [(receipt([i], i), receipt(list(range(i+1)), i*(i+1)//2))
                for i in range(1, 41)]
        self.assertEqual(verify_additions(receipt([0], 0), rows)[1], set(range(41)))
        with self.assertRaisesRegex(ValueError, "wrong panels"):
            verify_additions(receipt([0], 0), rows, expected_panel_sets=[{2}])
        new, _ = rows[-1]
        rows[-1] = new, receipt(list(range(41)), 821)
        with self.assertRaisesRegex(ValueError, "cumulative endpoints"):
            verify_additions(receipt([0], 0), rows)


    def test_directed_integer_cross_and_off_lattice_factor(self):
        factor = {"dimension": 2, "R_upper_triangular_exact_dyadic": [["1", 0], ["-2", 0], ["3", 0]]}
        raw = [[[["-1", 0], ["2", 0]]], [[["1", 0], ["2", 0]]]]
        self.assertEqual(integer_cross(factor, raw), [[(-S, 2*S)], [(-S, 8*S)]])
        self.assertEqual(scaled_integer(("-1", -769), 768), -1)
        self.assertEqual(scaled_integer(("-1", -769), 768, upper=True), 0)
        factor["R_upper_triangular_exact_dyadic"][1] = ["-1", -801]
        with self.assertRaisesRegex(ArithmeticError, "off historical lattice"):
            integer_cross(factor, raw)
