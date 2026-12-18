import json
from fractions import Fraction as F
from pathlib import Path
import unittest

from flint import arb, arb_mat
from .residual import log_gram, shift_certificate
from .digamma import leading_arch_correction

HERE=Path(__file__).resolve().parent


class Residual(unittest.TestCase):
    def test_rank_bound_dominates_partial_exact_rows(self):
        modes=[0,2,4]
        first=20
        gram=log_gram(modes,first)
        for n in range(first,80,2):
            row=arb_mat(3,1,[(arb((2*n+1)*(2*m+1))).sqrt()/((n-m)*(n+m+1))
                             for m in modes])
            gram-=row*row.transpose()
        self.assertIsNotNone(shift_certificate(gram))

    def test_binary_scopes_and_nonzero_full_trial(self):
        d=json.loads((HERE/'RESIDUAL.json').read_bytes())
        test=json.loads((HERE/'ZERO_X.json').read_bytes())
        self.assertEqual(d['N_per_parity'],1050)
        for i,(result,control) in enumerate(zip(d['records'],test['records'],strict=True)):
            best=result['best_residual']
            self.assertEqual(len(result['head_degrees']),6+i)
            self.assertEqual(F(best['damping']),1)
            self.assertTrue(any(int(q[0]) for row in best['X_dyadic'] for q in row))
            self.assertEqual(F(best['certificate']['floor_exact']),F(1,2**(39+i)))
            self.assertEqual([r['certified'] for r in control['trials']],[False,False,False,True])
            self.assertEqual(leading_arch_correction(F(3,2),i,2100+i),arb(0))
        for k in ('L2_certified','L3_certified','RH_certified'):
            self.assertIs(d[k],False)
