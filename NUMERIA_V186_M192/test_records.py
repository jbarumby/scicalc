"""Detect accidental promotions, missing bands and duplicate charges."""

import copy
import json
from pathlib import Path
import unittest

from verify192 import verify


class RecordTest(unittest.TestCase):
    def test_mutations(self):
        for p in (0, 1):
            data = json.loads(
                Path(__file__).with_name(f"sector-192-{p}.json").read_bytes()
            )
            verify(data, p)
            for change in (
                "global",
                "missing",
                "gap",
                "band",
                "panel",
                "error",
                "edge",
                "reserve",
                "obstruction",
                "pivot",
            ):
                with self.subTest(p=p, change=change):
                    obj = copy.deepcopy(data)
                    a = obj["accounting"]
                    if change == "global":
                        obj["L2_certified"] = True
                    if change == "missing":
                        obj["trials"].pop()
                    if change == "gap":
                        obj["trials"][-1]["J"] = 192
                        obj["trials"][-1]["gap"] = 0
                    if change == "band":
                        a["ledger"].append(copy.deepcopy(a["ledger"][0]))
                    if change == "panel":
                        a["frequencies"]["panels"][1]["start"] -= 1
                    if change == "error":
                        a["error"]["dyadic"][1] -= 1
                    if change == "edge":
                        a["spatial"]["boundary_entries"] -= 1
                    if change == "reserve":
                        a["reserve"]["dyadic"][1] += 1
                    if change == "obstruction":
                        obj["obstruction"]["rayleigh"]["hi"] = ["1", -400]
                    if change == "pivot":
                        obj["trials"][-1]["blocks"].pop()
                    with self.assertRaises(ValueError):
                        verify(obj, p)


if __name__ == "__main__":
    unittest.main()
