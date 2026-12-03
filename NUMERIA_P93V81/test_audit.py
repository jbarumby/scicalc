"""Check V80 source authentication, the Schur bridge and checkpoint binding."""

from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from flint import arb_mat

from NUMERIA_P93V55_ADAPTIVE.checkpoint import CheckpointError, load_checkpoint, save_checkpoint

from .coupling import coupling
from .pilot import context, LABELS
from .source import SOURCE, deficit_endpoints, groups, read_source


class AuditTests(unittest.TestCase):
    def test_authenticated_width_table_and_cut(self):
        files, spectral, loc, width = read_source()
        self.assertEqual(spectral["accepted_omitted"], 3_907_341)
        self.assertEqual(len(groups(files["deficit11.csv"])), 2868)
        result = coupling(loc["c_exact"])
        self.assertEqual(Fraction(result["width_exact"]), width)
        self.assertEqual(result["cut_per_parity"], 3450)
        self.assertGreaterEqual(Fraction(result["tail_floor_lower_exact"]), Fraction(loc["tail_floor_exact"]))

    def test_cross_norm_and_quantitative_bridge(self):
        data = coupling(Fraction(71, 40))
        tau, mu = map(Fraction, (data["elimination_norm_upper_exact"], data["tail_floor_lower_exact"]))
        self.assertGreater(mu, Fraction(224, 1000))
        self.assertGreaterEqual(tau**2*mu, Fraction(data["cross_norm_squared_over_mu_upper_exact"]))
        self.assertEqual(Fraction(data["bridge_factor_lower_exact"]), 1/(1+tau)**2)
        self.assertEqual(sum(Fraction(row["young_weight_exact"]) for row in data["bands"])
                         + Fraction(2, 1024), 1)
        self.assertFalse(data["crossing_certified"])

    def test_tampered_archive_fails_before_parsing(self):
        with TemporaryDirectory() as name:
            archive = Path(name)/"source.zip"
            archive.write_bytes(SOURCE.read_bytes()+b"tampered")
            with self.assertRaisesRegex(ArithmeticError, "transport SHA-256"):
                read_source(archive)

    def test_head_penalty_retains_signed_endpoint_changes(self):
        bands = [[(20, 21, 100), (21, 22, 80)]]
        self.assertEqual(deficit_endpoints(bands, [2]), [(Fraction(20, 16), Fraction(-200, 10**6)),
                         (Fraction(21, 16), Fraction(40, 10**6)), (Fraction(22, 16), Fraction(160, 10**6))])

    def test_checkpoint_rejects_a_different_width_or_plan(self):
        def analytical_result(width):
            return {"pilot_localization_scheme": 3,
                    "coupling": {"width_exact": width, "cut_per_parity": 3450}}

        with TemporaryDirectory() as name:
            path = Path(name)/"checkpoint.gz"
            matrix = {label: arb_mat([[2, 1], [1, 2]]) for label in LABELS}
            contexts = [context(analytical_result(width), 2) for width in ("1472/1000", "1473/1000")]
            sha = save_checkpoint(path, matrix, context=contexts[0], symmetric=LABELS)
            shapes = {label: (2, 2) for label in LABELS}
            with self.assertRaises(CheckpointError):
                load_checkpoint(path, context=contexts[1], shapes=shapes, expected_sha256=sha, symmetric=LABELS)
