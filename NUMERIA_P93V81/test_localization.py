"""Focused signed-kernel and directed Schur checks for V81."""

import copy
import hashlib
import json
import unittest
from fractions import Fraction
from math import cos, pi, sin
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx
from scipy.integrate import quad

from NUMERIA_P93V81.localization import (
    CellMeanKernel,
    CROSS_SCALE,
    KERNEL_SCALE,
    PI_LO,
    PhaseUpper,
    certify_local_block,
    cross_bounds,
    exact_schur,
    run,
    verify,
)
from NUMERIA_P93V80.propose import P, START, STOP


class SignedLocalizationTests(unittest.TestCase):
    def test_cell_mean_primitive_matches_fourier_integral(self):
        width = Fraction(19, 13)
        with ctx.workprec(192):
            kernel = CellMeanKernel(width)
            for separation in (0, 1, 28, 65):
                with self.subTest(separation=separation):
                    def integrand(x):
                        sinc = 1 if x == 0 else sin(x/32)/(x/32)
                        return cos(x*separation/16)*sinc**2/pi

                    expected, _ = quad(integrand, 0, float(width), epsabs=1e-13)
                    actual = kernel.mean(separation)
                    self.assertLess(actual.rad(), 1e-42)
                    self.assertAlmostEqual(float(actual.mid()), expected, places=13)

    def test_local_parity_caps_have_positive_directed_pivots(self):
        with ctx.workprec(160):
            kernel = CellMeanKernel(Fraction(7, 5))
            mass = Fraction(1, 8)
            even, even_pivot = certify_local_block([1], [mass], 1, kernel)
            odd, odd_pivot = certify_local_block([1], [mass], -1, kernel)
            self.assertLess(0, odd)
            self.assertLess(odd, even)
            self.assertGreater(min(even_pivot, odd_pivot), 0)
            self.assertLess(float(kernel.signed(1, 1, 1).upper())*float(mass), float(even))
            self.assertLess(float(kernel.signed(1, 1, -1).upper())*float(mass), float(odd))

    def test_phase_cross_encloses_samples_and_is_symmetric(self):
        width = Fraction(1473, 1000)
        with ctx.workprec(160):
            phase = PhaseUpper(width, 25_000_000)
            starts = np.array([1, 34, 8500, 25_000_000], dtype=np.int64)
            for left, cap in zip(starts.tolist(), phase(starts).tolist(), strict=True):
                sampled = np.linspace(left/16, (left+2)/16, 257)
                exact = np.max(np.abs(np.sin(float(width)*sampled)/sampled))
                self.assertGreaterEqual(cap/KERNEL_SCALE, exact)

            left = np.array([72_000, 72_001, 72_035, 72_100], dtype=np.int64)
            offsets = np.array([0, 2, 3, 4], dtype=np.int64)
            matrix = cross_bounds(left, offsets, [Fraction(1, 16)]*4, width)
            self.assertTrue(np.array_equal(matrix, matrix.T))
            self.assertTrue(np.all(matrix.diagonal() == 0))
            self.assertTrue(np.all(matrix[np.triu_indices(3, 1)] > 0))

    def test_exact_schur_factors_apply_to_the_contributing_columns(self):
        cross = np.array([[0, CROSS_SCALE], [CROSS_SCALE, 0]], dtype=np.int64)
        diagonals = [Fraction(1, 3), Fraction(1, 5)]
        factors = [2, 4]
        weights = [2, 3]
        bound, worst = exact_schur(cross, diagonals, factors, weights)
        expected = [Fraction(2, 3) + 2/PI_LO, Fraction(4, 15) + Fraction(4, 3)/PI_LO]
        self.assertEqual((bound, worst), (max(expected), 0))
        with self.assertRaises(ArithmeticError):
            exact_schur(cross, diagonals, factors, [2, 0])

    def test_archived_localization_rejects_changed_weight_or_table(self):
        with TemporaryDirectory() as directory:
            table = Path(directory) / 'table.csv'
            spectrum = Path(directory) / 'spectral.json'
            table.write_bytes(b'left16,right16,deficit_micro\n72000,72001,1000\n72060,72061,85000\n')
            spectrum.write_text(json.dumps({
                'schema': 'NUMERIA.P93V80.ELEVEN_TERM_REPLAY.1', 'status': 'certified',
                'table_sha256': hashlib.sha256(table.read_bytes()).hexdigest(),
                'start': START, 'stop': STOP, 'prime_powers': [q for q, _ in P],
                'minimum_omitted_lower_dyadic': [1, -10],
                'minimum_listed_lower_dyadic': [1, -10],
                'tail_margin_lower_dyadic': [1, -10],
            }), encoding='ascii')
            report = run(table, spectrum)
            report['trials'] = {name: report['trials'][name] for name in ('uniform_32', 'adaptive_175')}
            self.assertEqual(verify(table, spectrum, report), report)
            changed = copy.deepcopy(report)
            changed['trials']['adaptive_175']['parities']['odd']['weights'][0] = 0
            with self.assertRaisesRegex(ArithmeticError, 'archived weights'):
                verify(table, spectrum, changed)

            table.write_bytes(table.read_bytes().replace(b'85000', b'85001'))
            with self.assertRaisesRegex(ArithmeticError, 'certified spectral input'):
                verify(table, spectrum, report)


if __name__ == '__main__':
    unittest.main()
