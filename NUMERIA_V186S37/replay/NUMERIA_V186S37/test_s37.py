"""Independent consistency and adversarial tests for the S37 physical pilots."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from flint import arb, arb_mat, ctx

from NUMERIA_V186S37.extended_congruence import cholesky_diagonal, certify
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.scalar_schur import correlation

HERE=Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_bytes())


class S37(unittest.TestCase):
    def test_schur_replay_and_no_promotion(self):
        root=HERE/'evidence'
        actual=certify(root/'ANISOTROPIC.json')
        self.assertEqual(actual,read(root/'EXTENDED_CONGRUENCE.json'))
        self.assertEqual([x['largest_certified_pilot_head'] for x in actual['records']],[5,6])
        for r in actual['records']:
            self.assertGreater(F(r['best']['Schur_floor_exact']),0)
            self.assertGreater(endpoint(r['best']['physical_pilot_floor_lower']),0)
        self.assertEqual(actual['cut_per_parity'],1050)
        self.assertFalse(actual['full_N1050_schur_certified'])
        for key in ('L2_certified','L3_certified','RH_certified'):
            self.assertFalse(actual[key])

    def test_independent_head_intervals_overlap(self):
        root=HERE/'evidence'
        probes=read(root/'PHYSICAL_PROBES.json')
        scalar=read(root/'SCALAR_SCHUR.json')
        with ctx.workprec(384):
            for i,row in enumerate(scalar['records']):
                self.assertTrue(row['pilot_strictly_positive'])
                h = row['physical_head']
                from_correlation=endpoint(h['head_lower']).union(endpoint(h['head_upper']))
                probe=probes['parities'][str(i)]['H_probes'][0]['physical_Weil']
                from_legendre=endpoint(probe['lower']).union(endpoint(probe['upper']))
                self.assertTrue(from_correlation.overlaps(from_legendre))
                self.assertEqual(probes['parities'][str(i)]['C_probes'][0]['n'],2100+i)
                self.assertEqual(probes['parities'][str(i)]['T_probes'][0]['m'],2100+i)

    def test_correlation_at_origin_edge_and_odd_crossing(self):
        self.assertEqual(correlation(arb(2),arb(0),0),arb(1))
        self.assertEqual(correlation(arb(2),arb(0),1),arb(1))
        self.assertEqual(correlation(arb(2),arb(4),0),arb(0))
        self.assertEqual(correlation(arb(2),arb(4),1),arb(0))
        self.assertLess(correlation(arb(2),arb(2),1),arb(0))

    def test_cholesky_fails_indefinite_matrix_with_positive_diagonal(self):
        self.assertIsNone(cholesky_diagonal(arb_mat([[1,2],[2,1]]),arb(0)))
        self.assertIsNotNone(cholesky_diagonal(arb_mat([[2,1],[1,2]]),arb(0)))
        self.assertIsNone(cholesky_diagonal(arb_mat([[2,1],[1,2]]),arb(1)))

    def test_localized_cap_and_pure_tail_distinction(self):
        hist=HERE.parent/'AUDIT_REPLAY_FULL'/'results'
        cap=read(hist/'CAP.json')
        witness=read(hist/'PURE_Q_AUDIT.json')
        for r in witness['checked']:
            p=r['parity']
            mantissa,power=r['Rayleigh_deficit_plus_Young_lower_dyadic']
            self.assertLess(F(cap['parities'][p]['refined_exceptional_localization_cap_exact']),F(49,25))
            self.assertGreater(F(int(mantissa))*F(2)**power,F(49,25))
        self.assertEqual(witness['N_per_parity'],1050)
