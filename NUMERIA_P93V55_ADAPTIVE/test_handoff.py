"""Exercise a complete checkpoint handoff with small synthetic matrices."""

from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from flint import arb_mat

from .budget import ORDER, digest, plan
from .checkpoint import save_checkpoint
from .handoff import BITS, RANK, RESTORATION, SCHEMA, HandoffError, verify_handoff, verify_stage
from .progress import LABELS, checkpoint_context


class HandoffTests(unittest.TestCase):
    def setUp(self):
        self.enterContext(patch("NUMERIA_P93V55_ADAPTIVE.progress.CHECKPOINTS", (2, 3, 4)))
        self.enterContext(patch("NUMERIA_P93V55_ADAPTIVE.handoff.MIN_SOURCE", 3))
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.evidence, self.checkpoints = self.root / "evidence", self.root / "checkpoints"
        self.evidence.mkdir()
        self.checkpoints.mkdir()
        self.data = plan()
        self.stages = [self.stage(n) for n in (2, 3)]
        self.record = self.stages[-1]["checkpoint"]
        self.path = self.checkpoints / self.record["file"]
        digest_value = save_checkpoint(self.path, {label: arb_mat(3, 3) for label in LABELS},
                                       context=self.record["context"], symmetric=LABELS)
        self.record.update(data_sha256=digest_value, gzip_bytes=self.path.stat().st_size)
        self.progression = {"schema": SCHEMA, "cut": self.data["cut"], "precision_bits": BITS,
                            "selected_rank": RANK, "quadrature_order": ORDER,
                            "analytic_budget_sha256": digest(self.data), "stages": self.stages,
                            "head_at_cut_certified": False, "crossing_certified": False}
        self.write_metadata()

    def stage(self, n):
        return {"modes": n, "certified": True, "resumed_data_sha256": None, "sectors": [
            {"parity": parity, "status": "certified", "rank": RANK, "dimension": n,
             "residual_head_sha256": "a" * 64, "scaled_head_floor_lower_dyadic": ["3", -1],
             "residual_head_floor_lower_dyadic": ["1", -120], "reduced_gate_floor_lower_dyadic": None,
             "residual_frobenius_squared_upper_dyadic": ["0", 0], "whole_head_floor_lower_dyadic": ["1", -120]}
            for parity in (0, 1)
        ], "checkpoint": {
            "file": f"head-{n}-rank-{RANK}-p{BITS}.gz", "data_sha256": "b" * 64, "gzip_bytes": 1,
            "context": checkpoint_context(self.data, n, RANK, BITS), "restoration": RESTORATION,
        }}

    def write_metadata(self):
        (self.evidence / "progression.json").write_text(json.dumps(self.progression), encoding="utf-8")
        for stage in self.stages:
            (self.evidence / f"stage_{stage['modes']}.json").write_text(json.dumps(stage, indent=2) + "\n",
                                                                       encoding="utf-8")
        self.path.with_suffix(".json").write_text(json.dumps(self.record), encoding="utf-8")

    def verify(self, **options):
        return verify_handoff(self.evidence, self.checkpoints, **options)

    def test_complete_handoff_derives_progress_resume(self):
        result = self.verify(source_modes=3, target=4, expected_sha256=self.record["data_sha256"])
        self.assertEqual(result.resume, (self.path, self.record["data_sha256"], 3))
        self.assertEqual(result.stage, self.stages[-1])
        with self.assertRaisesRegex(HandoffError, "expected digest"):
            self.verify(expected_sha256="0" * 64)

    def test_rejects_stage_mismatch_and_self_consistent_wrong_model(self):
        partial = deepcopy(self.stages[-1])
        partial["certified"] = False
        (self.evidence / "stage_3.json").write_text(json.dumps(partial), encoding="utf-8")
        with self.assertRaisesRegex(HandoffError, "differs from the progression"):
            self.verify()
        self.record["context"]["plan_sha256"] = "0" * 64
        self.write_metadata()
        with self.assertRaisesRegex(HandoffError, "independent model context"):
            self.verify()

    def test_rejects_sidecar_and_gzip_tampering(self):
        self.path.with_suffix(".json").write_text(json.dumps({**self.record, "gzip_bytes": 1}), encoding="utf-8")
        with self.assertRaisesRegex(HandoffError, "sidecar differs"):
            self.verify()
        self.path.write_bytes(self.path.read_bytes() + b"padding")
        self.write_metadata()
        with self.assertRaisesRegex(HandoffError, "size differs"):
            self.verify()
        rows = gzip.decompress(self.path.read_bytes()[:-7]).splitlines(keepends=True)
        rows[1] = rows[1].replace(b"[0,0,0,0]", b"[1,0,0,0]")
        self.path.write_bytes(gzip.compress(b"".join(rows), mtime=0))
        self.record["gzip_bytes"] = self.path.stat().st_size
        self.write_metadata()
        with self.assertRaisesRegex(HandoffError, "payload or digest differs"):
            self.verify()

        rows[1] = rows[1].replace(b"[1,0,0,0]", b"[1,0,-1,0]")
        forged = sha256(b"".join(rows[:-1])).hexdigest()
        rows[-1] = f'{{"sha256":"{forged}"}}\n'.encode("ascii")
        self.path.write_bytes(gzip.compress(b"".join(rows), mtime=0))
        self.record.update(data_sha256=forged, gzip_bytes=self.path.stat().st_size)
        self.write_metadata()
        with self.assertRaisesRegex(HandoffError, "invalid checkpoint gzip dyadic ball"):
            self.verify()

    def test_direct_and_shifted_stage_floors(self):
        stage = self.stages[-1]
        previous = self.stages[0]
        previous_sha = sha256((self.evidence / "stage_2.json").read_bytes()).hexdigest()
        stage.update(leading_stage_sha256=previous_sha,
                     leading_checkpoint_data_sha256=previous["checkpoint"]["data_sha256"])
        for row in stage["sectors"]:
            row.update(method="shifted_schur_extension", leading_modes=2,
                       leading_floor_lower_dyadic=["1", -120], shift_dyadic=["1", -121],
                       whole_head_floor_lower_dyadic=["1", -121],
                       approximation_residual_frobenius_squared_upper_dyadic=["0", 0],
                       small_gate={"status": "certified", "prefixes": [
                           {"size": 1, "certified": True, "row_margin_lower_dyadic": ["1", -3]},
                       ]})
            del row["scaled_head_floor_lower_dyadic"]
        self.assertEqual(verify_stage(stage, 3), stage)
        self.write_metadata()
        self.assertEqual(self.verify().modes, 3)
        self.stages.pop(0)
        stage["resumed_data_sha256"] = previous["checkpoint"]["data_sha256"]
        (self.evidence / "resumed_from.json").write_text(json.dumps({
            "stage_sha256": previous_sha, "stage": previous,
        }), encoding="utf-8")
        self.write_metadata()
        self.assertEqual(self.verify().modes, 3)
        stage["leading_stage_sha256"] = "e" * 64
        self.write_metadata()
        with self.assertRaisesRegex(HandoffError, "digests do not match"):
            self.verify()
        stage["sectors"][0]["whole_head_floor_lower_dyadic"] = ["0", 0]
        with self.assertRaisesRegex(HandoffError, "invalid directed parity proof"):
            verify_stage(stage, 3)

    def test_checked_inherited_prefix_cannot_be_extended_by_metadata(self):
        source = {"largest_certified_prefix_per_parity": 2}
        (self.evidence / "transfer_rank0.json").write_text(json.dumps(source), encoding="utf-8")
        with patch("NUMERIA_P93V55_ADAPTIVE.handoff.transfer", return_value=source):
            self.stages[0]["sectors"] = [
                {"status": "certified", "parity": parity, "method": "v49_loewner", "supporting_prefix": 2}
                for parity in (0, 1)
            ]
            self.write_metadata()
            self.assertEqual(self.verify().modes, 3)
            self.stages[1]["sectors"] = deepcopy(self.stages[0]["sectors"])
            for row in self.stages[1]["sectors"]:
                row["supporting_prefix"] = 3
            self.write_metadata()
            with self.assertRaisesRegex(HandoffError, "exceeds the independently verified V49 prefix"):
                self.verify()


if __name__ == "__main__":
    unittest.main()
