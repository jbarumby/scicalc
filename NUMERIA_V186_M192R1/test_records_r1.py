"""Mutations of the exact reference data must not be certified."""

import copy
import unittest
from pathlib import Path

from check_r1 import FLAGS, read_json, verify, verify_audit, verify_files

HERE = Path(__file__).resolve().parent


class Records(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = [
            read_json((HERE / f"sector-{p}.json").read_bytes()) for p in (0, 1)
        ]

    def reject(self, path, value):
        for p, original in enumerate(self.files):
            with self.subTest(p=p, path=path):
                obj = copy.deepcopy(original)
                parent = obj
                for k in path[:-1]:
                    parent = parent[k]
                k = path[-1]
                parent[k] = value(parent[k]) if callable(value) else value
                with self.assertRaises(ValueError):
                    verify(obj, p)

    def test_references(self):
        verify_files(HERE)

    def test_flags(self):
        for k in (*FLAGS, "target_certified"):
            self.reject([k], lambda x: not x)
        self.reject(["base_commit"], "main")

    def test_gaps(self):
        self.reject(["index"], 193)
        self.reject(["M192R1", "tail_start"], 194)
        self.reject(["M192R1", "accounting", "ledger", 0, "hi"], 2999)
        self.reject(["M192R1", "accounting", "ledger", 1, "lo"], 2999)
        self.reject(["M192R1", "accounting", "frequencies", "panels", 2, "start"], 169)
        self.reject(["M192R1", "accounting", "spatial", "boundary_entries"], 190)

    def test_duplication(self):
        with self.assertRaises(ValueError):
            read_json('{"components":{"errors":1,"errors":1}}')
        self.reject(["M192R1", "accounting", "ledger"], lambda z: z + z[:1])
        self.reject(["M192R1", "accounting", "error", "dyadic", 1], lambda x: x + 1)
        self.reject(["M192R1", "accounting", "reserve", "dyadic", 1], lambda x: x - 1)
        self.reject(
            ["M192R1", "cases", 1, "refined_direction", "components"],
            lambda obj: dict(obj, old_exterior=obj["exterior_log"]),
        )

    def test_schur(self):
        path = ["M192R1", "cases", 1, "diagnosis"]
        self.reject(path + ["status"], "negative_minorant")
        self.reject(path + ["A", "blocks"], lambda z: z[:-1])
        self.reject(path + ["full_cholesky", "blocks", 3, "first_coordinate"], 60)
        self.reject(
            path
            + [
                "full_cholesky",
                "blocks",
                0,
                "min_Cholesky_diagonal_lower",
                "dyadic",
                0,
            ],
            "0",
        )
        self.reject(
            path + ["refined_trial", "residual_debit_upper", "dyadic", 1],
            lambda x: x - 1,
        )
        self.reject(path + ["physical_floor", "dyadic", 1], lambda x: x + 1)
        self.reject(path + ["sigma_lower", "dyadic", 0], "0")
        self.reject(["changes", 1, "sigma_change", 0], "1")

    def test_signs(self):
        self.reject(["M192", "diagnosis", "status"], "positive")
        self.reject(["M192R1", "cases", 0, "integer_direction", 192], "0")
        self.reject(["M192R1", "cases", 0, "integer_rayleigh", "hi", 0], "1")
        self.reject(["M192R1", "cases", 1, "integer_rayleigh", "lo", 0], "-1")
        self.reject(
            [
                "M192R1",
                "cases",
                1,
                "historical_direction",
                "components",
                "exterior_log",
                "hi",
                0,
            ],
            "1",
        )
        self.reject(["M192R1", "scan", "trials", 1, "change", "lo", 0], "-1")
        self.reject(["M192R1", "scan", "selected"], 0)

    def test_audit(self):
        a = read_json((HERE / "RESULTS.json").read_bytes())["binet"]
        for field in ("moment", "bernoulli"):
            altered = copy.deepcopy(a)
            altered["moments"][2][field] = "1"
            with self.assertRaises(ValueError):
                verify_audit(altered)
        a["coefficients"][0] = "1/24"
        with self.assertRaises(ValueError):
            verify_audit(a)


if __name__ == "__main__":
    unittest.main()
