from copy import deepcopy
import unittest

from NUMERIA_P93V183.consolidate import check_consolidation, compare, read_receipt


def make_receipt(panels, low, high):
    return {
        "coordinates": "diag(R,I)",
        "context_sha256": "a" * 64,
        "lattice_bits": 768,
        "panels": panels,
        "blocks": {
            p: {"C": [[[low, high]]], "D": [[[low, high]]]}
            for p in ("even", "odd")
        },
    }


def sample(panels, low, high):
    return read_receipt(make_receipt(panels, low, high), old_modes=1, new_modes=1)


class ConsolidationTests(unittest.TestCase):
    def test_signed_big_integer_endpoints(self):
        scale = 1 << 765
        old = sample([1], -scale, scale)
        incremental = sample([2], scale, scale + 1)
        total = sample([1, 2], 0, 2 * scale + 1)
        self.assertEqual(check_consolidation(old, incremental, total), 2)

    def test_rejects_duplicate_panel(self):
        a = sample([1], 0, 1)
        with self.assertRaisesRegex(ValueError, "overlap"):
            check_consolidation(a, a, sample([1], 0, 2))

    def test_rejects_single_altered_bit(self):
        a = sample([1], 0, 1)
        b = sample([2], -2, 3)
        with self.assertRaisesRegex(ValueError, "wrong exact"):
            check_consolidation(a, b, sample([1, 2], -2, 5))

    def test_overlap_is_not_equality(self):
        actual = sample([1], -1, 2)
        candidate = sample([1], 0, 1)
        result = compare(actual, candidate)
        self.assertEqual(result["even"]["blocks"]["C"]["disjoint_entries"], 0)
        self.assertEqual(result["even"]["joint_operator_upper_lattice"], "4")

    def test_rejects_context_or_dtype(self):
        data = make_receipt([2], 0, 1)
        other = deepcopy(data)
        other["context_sha256"] = "b" * 64
        with self.assertRaisesRegex(ValueError, "like coordinates"):
            compare(
                read_receipt(data, old_modes=1, new_modes=1),
                read_receipt(other, old_modes=1, new_modes=1),
            )
        data["blocks"]["even"]["D"][0][0] = [False, 1]
        with self.assertRaisesRegex(ValueError, "canonical"):
            read_receipt(data, old_modes=1, new_modes=1)
