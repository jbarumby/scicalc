import json
import unittest
from fractions import Fraction

from . import provenance as audit


class ProvenanceTests(unittest.TestCase):
    def test_public_readers_and_exact_window(self):
        data = audit.verify()
        self.assertEqual(audit.digest(audit.read_table()), audit.V86_CSV_SHA)
        self.assertEqual(audit.read_spectral(), data["v86"]["spectral_evidence"])
        self.assertEqual(data["v86"]["table_structure"]["initial_gap_tiles"], 10_499_215)
        self.assertEqual(data["v86"]["run_conclusion"], "failure")
        closed = data["v84"]
        self.assertEqual(Fraction(closed["whole_window_floor_exact"]),
                         Fraction(closed["bridge_exact"]) * Fraction(closed["head_floors_exact"][0]))
        self.assertFalse(data["prime_23_crossing_certified"])

    def test_wrong_transport_pin_rejected(self):
        with self.assertRaisesRegex(ValueError, "transport identity"):
            audit.read_archive(audit.V86_TABLE, "0"*64, 284904, audit.V86_MEMBERS)

    def test_changed_member_rejected_by_manifest(self):
        files = audit.read_archive(audit.V84_CROSSING, audit.V84_CROSSING_SHA, 13459,
                                   audit.V84_CROSSING_NAMES)
        files["crossing.json"] += b" "
        with self.assertRaisesRegex(ValueError, "complete payload"):
            audit.verify_manifest(files)

    def test_reclassified_table_cell_rejected(self):
        table = b"left16,right16,deficit_micro\n72000,72001,3\n72000,72001,4\n"
        with self.assertRaisesRegex(ValueError, "overlapping"):
            audit.table_structure(table)

    def test_zero_head_floor_rejected(self):
        files = audit.read_archive(audit.V84_CROSSING, audit.V84_CROSSING_SHA, 13459,
                                   audit.V84_CROSSING_NAMES)
        sectors = json.loads(files["crossing.json"])["finite_heads"]
        sectors[0]["whole_head_floor_lower_dyadic"] = ["0", 0]
        with self.assertRaisesRegex(ValueError, "invalid finite head"):
            audit.sector_floors(sectors, 3450)

    def test_invalid_elimination_bridge_rejected(self):
        files = audit.read_archive(audit.V84_CROSSING, audit.V84_CROSSING_SHA, 13459,
                                   audit.V84_CROSSING_NAMES)
        floors = audit.sector_floors(json.loads(files["crossing.json"])["finite_heads"], 3450)
        coupling = json.loads(files["analytic.json"])["coupling"]
        coupling["bridge_factor_lower_exact"] = "1"
        with self.assertRaisesRegex(ValueError, "Schur bridge"):
            audit.bridge(coupling, floors)
