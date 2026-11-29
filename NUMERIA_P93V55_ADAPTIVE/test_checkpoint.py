"""Check containment, plan binding, corruption handling, and atomicity."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from flint import arb, arb_mat, ctx

from .checkpoint import CheckpointError, load_checkpoint, save_checkpoint


PLAN = {"plan_sha256": "1"*64, "modes": 3, "bits": 512, "cut": 3150}


class CheckpointTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "matrix.jsonl.gz"
        with ctx.workprec(512):
            uncertain = arb("0.37 +/- 1e-96")
            large_mantissa = arb((2**500 + 1, -490))
            self.matrices = {
                "columns": arb_mat([[arb(0)], [arb("0.7")], [large_mantissa]]),
                "head": arb_mat([[large_mantissa, uncertain, arb(0)],
                                 [uncertain, arb(-3), uncertain],
                                 [arb(0), uncertain, arb(1)/7]]),
            }
        self.shapes = {"head": (3, 3), "columns": (3, 1)}
        self.symmetric = ("head",)

    def save(self):
        return save_checkpoint(self.path, self.matrices, context=PLAN, symmetric=self.symmetric)

    def load(self, **kwargs):
        return load_checkpoint(
            self.path, context=PLAN, shapes=self.shapes, symmetric=self.symmetric, **kwargs,
        )

    def test_round_trip_is_deterministic_and_outward_at_lower_precision(self):
        digest = self.save()
        original_bytes = self.path.read_bytes()
        self.assertEqual(digest, self.save())
        self.assertEqual(original_bytes, self.path.read_bytes())
        with ctx.workprec(64):
            restored, read_digest = self.load(expected_sha256=digest)
            self.assertEqual(read_digest, digest)
            for name, matrix in restored.items():
                for original, saved in zip(self.matrices[name].entries(), matrix.entries(), strict=True):
                    self.assertEqual(original.mid(), saved.mid())
                    self.assertTrue(saved.contains(original))

    def test_symmetric_encoding_cannot_discard_distinct_balls(self):
        previous_digest = self.save()
        previous_bytes = self.path.read_bytes()
        self.matrices["head"][0, 1] = arb(10)
        with self.assertRaisesRegex(CheckpointError, "discard distinct"):
            self.save()
        self.assertEqual(previous_bytes, self.path.read_bytes())
        self.assertEqual(self.load(expected_sha256=previous_digest)[1], previous_digest)
        self.assertEqual(list(self.path.parent.iterdir()), [self.path])

    def test_streaming_verification_checks_both_live_triangles(self):
        digest = self.save()
        checked, read_digest = self.load(expected_sha256=digest, live=self.matrices)
        self.assertIs(checked["head"], self.matrices["head"])
        self.assertEqual(read_digest, digest)
        self.matrices["head"][0, 1] = arb(10)
        with self.assertRaisesRegex(CheckpointError, "enclose the live interval"):
            self.load(expected_sha256=digest, live=self.matrices)

    def test_unexpected_plan_or_dimensions_are_rejected(self):
        self.save()
        for context, shapes in (
            ({**PLAN, "plan_sha256": "2"*64}, self.shapes),
            ({**PLAN, "bits": 768}, self.shapes),
            (PLAN, {**self.shapes, "head": (4, 4)}),
        ):
            with self.assertRaisesRegex(CheckpointError, "context or expected shapes differ"):
                load_checkpoint(
                    self.path, context=context, shapes=shapes, symmetric=self.symmetric,
                )

    def test_payload_and_external_digest_are_separately_checked(self):
        trusted_digest = self.save()
        lines = gzip.decompress(self.path.read_bytes()).splitlines(keepends=True)
        row = json.loads(lines[1])
        row[2][0][0] = 15
        lines[1] = json.dumps(row, separators=(",", ":")).encode("ascii") + b"\n"
        self.path.write_bytes(gzip.compress(b"".join(lines)))
        with self.assertRaisesRegex(CheckpointError, "payload SHA-256 mismatch"):
            self.load()
        forged_digest = sha256(b"".join(lines[:-1])).hexdigest()
        lines[-1] = f'{{"sha256":"{forged_digest}"}}\n'.encode("ascii")
        self.path.write_bytes(gzip.compress(b"".join(lines)))
        self.assertEqual(self.load()[1], forged_digest)
        with self.assertRaisesRegex(CheckpointError, "external digest"):
            self.load(expected_sha256=trusted_digest)

    def test_truncated_gzip_and_negative_radius_are_rejected(self):
        self.save()
        compressed = self.path.read_bytes()
        self.path.write_bytes(compressed[:-4])
        with self.assertRaises(CheckpointError):
            self.load()
        lines = gzip.decompress(compressed).splitlines(keepends=True)
        row = json.loads(lines[1])
        row[2][0][2] = -1
        lines[1] = json.dumps(row).encode("ascii") + b"\n"
        self.path.write_bytes(gzip.compress(b"".join(lines)))
        with self.assertRaisesRegex(CheckpointError, "negative stored radius"):
            self.load()

    def test_empty_rank_columns_are_preserved(self):
        matrix = arb_mat(3, 0)
        digest = save_checkpoint(self.path, {"columns": matrix}, context=PLAN)
        restored, _ = load_checkpoint(
            self.path, context=PLAN, shapes={"columns": (3, 0)}, expected_sha256=digest,
        )
        self.assertEqual((restored["columns"].nrows(), restored["columns"].ncols()), (3, 0))


if __name__ == "__main__":
    unittest.main()
