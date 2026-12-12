import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from NUMERIA_P93V186 import scheduler as s


class SchedulerTests(unittest.TestCase):
    def test_partition_leases_and_initial_panels(self):
        ledger = s.bootstrap()
        ledger["methodology_sha256"] = "a"*64
        result = s.plan(ledger, 5)
        ids = [int(p) for j in result["matrix"]["include"] for p in j["panels"].split(",")]
        self.assertEqual(result["pending_panels"], 214)
        self.assertEqual(len(ids), len(set(ids)))
        self.assertFalse(set(ids) & set(s.PRIOR+s.LEASE))
        self.assertEqual(ids[:5], [144,145,146,147,148])
        initial = [int(p) for j in result["matrix"]["include"] if j["phase"]=="V142_initial"
                   for p in j["panels"].split(",")]
        self.assertEqual(set(initial), s.V142_PANELS)
        self.assertEqual(len(s.plan(ledger, 5, 1)["matrix"]["include"]), 1)

    def test_completed_panel_not_replanned(self):
        record = s.bootstrap()
        record["methodology_sha256"] = "a"*64
        next(p for p in record["panels"] if p["panel"] == 144)["checkpoint"] = {"sha256":"1"*64}
        p = s.plan(record, 1, 1)
        self.assertEqual(p["matrix"]["include"][0]["panels"], "145")
        self.assertEqual(p["pending_panels"], 213)

    def test_signed_dyadics(self):
        self.assertTrue(s.ordered(["-4",-10],["-1",-10]))
        self.assertTrue(s.ordered(["-1",-8],["-4",-10]))
        self.assertFalse(s.ordered(["-1",-10],["-1",-9]))
        with self.assertRaisesRegex(ValueError, "bounded"):
            s.ordered(["1",-100001],["1",0])

    def test_checkpoint_scope_and_tampered_bytes(self):
        pair = [["-1",-4],["0",0]]
        B = [[pair]*50]*612
        D = [[pair]*50]*50
        c = {"panel":144, "interval":["1272","1288"], "bits":768,
             "node_indices":list(range(144)), "backend":"cylindrical",
             "rule_source_compatible":True, "evaluator_revision":"test", **s.SOURCE_PINS}
        d = {"context":c,"B":[B,B],"D":[D,D],"C":[],
             "archive_containment_verified":False,"full_panel":True}
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/"panel-144.json.gz"
            p.write_bytes(gzip.compress(json.dumps(d).encode(), mtime=0))
            pin = p.with_name("panel-144.sha256")
            pin.write_text(s.file_hash(p)+"\n")
            rec = s.check_checkpoint(p,c)
            self.assertFalse(rec["original_C_D_comparison"])
            self.assertEqual(rec["nodes"],144)
            p.write_bytes(p.read_bytes()+b"tamper")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                s.check_checkpoint(p,c)

    def test_conflicting_checkpoint_is_rejected(self):
        known = {}
        s.combine(known,144,{"sha256":"a"*64})
        s.combine(known,144,{"sha256":"a"*64})
        with self.assertRaisesRegex(ValueError, "conflicting"):
            s.combine(known,144,{"sha256":"b"*64})
