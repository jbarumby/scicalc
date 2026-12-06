import unittest

from . import provenance as audit


class ProvenanceTests(unittest.TestCase):
    def test_original_archive_and_four_independent_floors(self):
        gram = audit.read_gram()
        report = audit.verify()
        self.assertEqual(gram["table_sha256"], report["table_sha256"])
        self.assertEqual(report["projected_gram_floors_replayed"], 4)
        self.assertTrue(all(audit.dyadic(row["smallest_shifted_schur_pivot_lower_dyadic"]) > 0
                            for row in report["spaces"]))
        self.assertFalse(report["ordinary_full_head_certified"])

    def test_wrong_transport_hash_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "transport identity"):
            audit.read_archive(audit.SOURCE, "0"*64, 94588, audit.MEMBERS)

    def test_changed_document_is_rejected_by_manifest(self):
        files = audit.read_archive(audit.SOURCE, audit.SOURCE_SHA, 94588, audit.MEMBERS)
        files["gram.json"] += b" "
        with self.assertRaisesRegex(ValueError, "complete payload"):
            audit.verify_manifest(files)

    def test_reversed_interval_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "interval is reversed"):
            audit.enclosure([["1", 0], ["0", 0]])

    def test_nonsymmetric_gram_is_rejected(self):
        entries = audit.read_gram()["parities"][0]["projected"][0]["gram_intervals"]
        entries[1][0] = [["1", 0], ["1", 0]]
        with self.assertRaisesRegex(ValueError, "Gram not symmetric"):
            audit.check_projected_floor(entries, ["1", -40])

    def test_unjustified_floor_is_rejected(self):
        entries = audit.read_gram()["parities"][0]["projected"][0]["gram_intervals"]
        with self.assertRaisesRegex(ValueError, "shifted Gram Schur pivot"):
            audit.check_projected_floor(entries, ["10000", 0])
