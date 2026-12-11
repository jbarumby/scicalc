from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from NUMERIA_P93V183.audit import REPO, authenticate_zip, ledger, validate_name


class EvidenceTests(unittest.TestCase):
    def test_public_ledger(self):
        result = ledger(REPO, None)
        self.assertEqual(len(result["reported_hash_chain"]), 39)
        self.assertFalse(result["full_v182_consolidation_replayed"])
        self.assertFalse(result["head650_release"])
        self.assertEqual(len(result["panel_partition"]["assembled_reported"]), 248)
        self.assertEqual(result["panel_partition"]["localized_omission_conditional"], list(range(103, 109)))
        self.assertEqual(result["panel_partition"]["assembled_nodes_reported"], 35712)

    def test_manifest_byte_integrity(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.zip"
            expected = sha256(b"original").hexdigest()
            for payload, should_pass in ((b"original", True), (b"modified", False)):
                with ZipFile(path, "w") as bundle:
                    bundle.writestr("v/SHA256SUMS", f"{expected}  ./result.json\n")
                    bundle.writestr("v/result.json", payload)
                if should_pass:
                    self.assertEqual(authenticate_zip(path, 1), ["v/result.json"])
                else:
                    with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                        authenticate_zip(path, 1)

    def test_reject_ambiguous_paths(self):
        for path in ("../other", "/abs", "x//y", "x\\y", "./x"):
            with self.subTest(path=path), self.assertRaises(ValueError):
                validate_name(path)
