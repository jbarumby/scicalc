from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from . import analytic_omissions as a

try:
    from flint import arb, ctx
except ImportError:
    arb = ctx = None


class AnalyticOmissionsTests(unittest.TestCase):
    def test_schedule_and_scope(self):
        schedule = a.panel_schedule()
        self.assertEqual(len(schedule), 349)
        self.assertEqual(schedule[92][1], 480)
        self.assertEqual(schedule[96], (512, 528, 1))
        self.assertEqual(schedule[97], (528, 544, 1))
        self.assertEqual(a.OMITTED, (*range(93), 96, 97))
        self.assertFalse(set(a.OMITTED) & set(a.LOCALIZED))

    def test_rational_constants_and_rounding(self):
        lower, upper = a.pi_bounds()
        self.assertLess(2*a.WIDTH_UPPER, lower)
        self.assertLess(upper, F(22, 7))
        lower, upper = a.log_bounds(2)
        self.assertLess(F(693147, 10**6), lower)
        self.assertLess(upper, F(693148, 10**6))
        for q, expected in ((F(0), F(0)), (F(1, 4), F(1, 2)), (F(2), F(3, 2))):
            self.assertEqual(a.upward_sqrt(q, bits=2), expected)
        with self.assertRaises(ArithmeticError):
            a.squared_tails(545)

    def test_certificate_reproduces_exactly_and_beats_cap(self):
        result = a.certify()
        committed = Path(__file__).with_name('analytic-omissions.json')
        self.assertEqual(result, json.loads(committed.read_text()))
        self.assertFalse(result['original_factor_bytes_verified'])
        self.assertEqual(result['analytic_panel_count'], 95)
        even, odd = map(F, result['joint_upper_exact_by_parity'])
        self.assertTrue(0 < even < F(1011, 10**34) < a.LEGACY_CAP)
        self.assertTrue(0 < odd < F(3590, 10**35) < a.LEGACY_CAP)
        self.assertEqual(result['localized_panels_outside_scope'], list(range(103, 109)))

    def test_adversarial_hashes(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / 'mutated.json'
            path.write_bytes(a.BETA_PATH.read_bytes() + b' ')
            with self.assertRaisesRegex(ArithmeticError, 'beta SHA-256'):
                a.beta_caps(path)
            path.write_bytes(gzip.compress(b'{}'))
            with self.assertRaisesRegex(ArithmeticError, 'R SHA-256'):
                a.factor_norm_squares(path)

    def test_dyadic_factor_accumulation_with_fixture(self):
        fixture = {'schema': 'NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1',
                   'precision_bits': 768, 'source_commit': a.SOURCE_COMMIT,
                   'source_joint_sha256': a.SOURCE_JOINT_SHA, 'source_prepared_sha256': a.SOURCE_PREPARED_SHA,
                   'parities': [{'parity': p, 'precision_bits': 768, 'dimension': 2,
                                 'R_upper_triangular_exact_dyadic': entries}
                                for p, entries in enumerate([[['1', 0], ['-3', -2], ['5', -1]],
                                                            [['2', 0], ['0', -900], ['3', -1]]])]}
        raw = gzip.compress(json.dumps(fixture).encode(), mtime=0)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / 'fixture.json.gz'
            path.write_bytes(raw)
            with patch.object(a, 'FACTOR_SHA', sha256(raw).hexdigest()), patch.object(a, 'OLD_DIMENSION', 2):
                self.assertEqual(a.factor_norm_squares(path), (F(125, 16), F(25, 4)))

    @unittest.skipUnless(arb is not None, 'optional Arb cylindrical cross-check')
    def test_cylindrical_bessel_partial_sums(self):
        with ctx.workprec(2048):
            for cutoff in (480, 528, 544):
                q = a.WIDTH_UPPER * cutoff
                z = arb(q.numerator)/q.denominator
                partial = [arb(0), arb(0)]
                for n in range(a.FIRST_DEGREE, a.FIRST_DEGREE + 8):
                    spherical = (arb.pi()/(2*z)).sqrt() * z.bessel_j(arb(n)+arb(1)/2)
                    self.assertGreater(spherical, 0)
                    partial[n % 2] += (2*n+1)*spherical**2
                for enclosure, upper in zip(partial, a.squared_tails(cutoff), strict=True):
                    self.assertGreater(enclosure, 0)
                    self.assertLess(enclosure, arb(upper.numerator)/upper.denominator)


if __name__ == '__main__':
    unittest.main()
