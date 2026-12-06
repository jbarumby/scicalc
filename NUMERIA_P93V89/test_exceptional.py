"""Independent checks for the exceptional integration and certificate format."""

from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from flint import arb, arb_mat, ctx

from NUMERIA_P93V85.prime23 import ball
from NUMERIA_P93V87.phase import PI_LO
from NUMERIA_P93V88.gram import NODES, interpolation_weights

from .exceptional import _eta_design, _gram_record, interpolation_debit, pack_matrix, unpack_matrix


class ExceptionalTests(unittest.TestCase):
    def test_interpolation_remainder_encloses_exact_cosine_integral(self):
        a = F(1567, 1000)
        nodes = [F(j,NODES-1)-F(1,2) for j in range(NODES)]
        powers = [(F(1,2)**(j+1)-F(-1,2)**(j+1))/(j+1) for j in range(NODES)]
        weights = interpolation_weights(nodes,powers,0)
        with ctx.workprec(256):
            amp = ball(2*a/PI_LO)
            exact = amp*ball(a).sin()/ball(a)
            approximation = amp*sum((ball(w)*ball(2*a*t).cos() for w,t in zip(weights,nodes,strict=True)),arb(0))
            self.assertLess(abs(exact-approximation).upper(),ball(interpolation_debit(a,F(1),F(1))))

    def test_export_uses_directed_dyadic_endpoints(self):
        with ctx.workprec(256):
            original = arb_mat(2,2,[arb.pi(),-arb.pi(),arb(1,arb(1)/3),arb(0)])
            replay = unpack_matrix(pack_matrix(original))
            for i in range(2):
                for j in range(2):
                    self.assertTrue(replay[i,j].contains(original[i,j]))

    def test_larger_eta_keeps_exterior_below_target(self):
        data = _eta_design()
        self.assertLess(F(data['baseline_eta_exact']),F(data['alternate_eta_exact']))
        self.assertLess(F(data['alternate_exterior_cap_exact']),F(49,25))
        self.assertGreater(int(data['alternate_outer_budget']['tail_floor_lower_dyadic'][0]),0)

    def test_archive_transport_digest_rejects_tamper(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'bad.zip'
            path.write_bytes(b'bad transport')
            with self.assertRaisesRegex(ArithmeticError,'V88 archive SHA-256'):
                _gram_record(path)


if __name__ == '__main__':
    unittest.main()
