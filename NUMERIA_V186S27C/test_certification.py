import copy
from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from flint import arb, arb_mat, ctx

from NUMERIA_V186S26.codec import pack, unpack
from . import aggregate_results as agg
from .legacy_to_nmrd1 import bound
from .schur import SCHEMA, certify, witness


class Inputs(unittest.TestCase):
    def test_dyadic_fields_are_exact(self):
        enclosure,floor=agg.decode_three_dyadics(['-3','-4'],['5','-4'],['1','-1500'])
        self.assertTrue(enclosure.contains(arb((-3,-4))))
        self.assertTrue(enclosure.contains(arb((5,-4))))
        self.assertEqual(floor,arb((1,-1500)))
        self.assertTrue(floor.is_exact())
        with self.assertRaises(ArithmeticError):
            agg.decode_three_dyadics(['1','-1'],['1','-2'],['1','-3'])

    def test_inventory_has_all_254_indices_with_95_omissions(self):
        plan,parents,prepared=agg.inputs()
        ids=[i for a in plan for i in a['panels']]
        self.assertEqual(len(ids),len(set(ids)))
        self.assertEqual(len(ids),254)
        self.assertEqual(set(range(349))-set(ids),agg.OMITTED)
        self.assertEqual(len(agg.OMITTED),95)
        self.assertEqual(set(ids),set(parents['latest']))
        self.assertEqual(prepared['id'],16950380037)

    def test_duplicate_and_shifted_jobs_are_rejected(self):
        inv=agg.authenticate(agg.HERE/'ci_inventory.json',agg.INVENTORY_SHA)
        catalog=agg.authenticate(agg.ROOT/'NUMERIA_V186S26'/'source_catalog.json',agg.CATALOG_SHA)
        defect=copy.deepcopy(catalog)
        defect['groups'][0]['panels'][0]=0
        with self.assertRaisesRegex(ArithmeticError,'batch mapping'):
            agg.coverage_plan(inv,defect)
        defect=copy.deepcopy(catalog)
        defect['sources'].append(defect['sources'][0])
        with self.assertRaisesRegex(ArithmeticError,'duplicate source panel'):
            agg.coverage_plan(inv,defect)

    def test_tampered_zip_rejected(self):
        with TemporaryDirectory() as directory:
            base=Path(directory)
            (base/'123.zip').write_bytes(b'suspect')
            with self.assertRaisesRegex(ArithmeticError,'transport digest'):
                agg.open_zip({'id':123,'bytes':7,'sha256':'0'*64},base,False)

    def test_signed_integer_aggregation_and_bad_codec(self):
        sums={}
        agg.sum_into(sums,'a',[[(-8,-6),(0,3)]])
        agg.sum_into(sums,'a',[[(4,7),(-10,-5)]])
        expected=[[(-4,1),(-10,-2)]]
        self.assertEqual(sums['a'],expected)
        blob=pack(expected,1,2)
        self.assertEqual(unpack(blob,1,2),expected)
        with self.assertRaises(ArithmeticError):
            unpack(blob,2,1)

    def test_old_checkpoint_conversion_uses_outward_signed_rounding(self):
        a=['-3',-769]
        b=['5',-769]
        self.assertEqual((bound(a,False),bound(a,True)),(-2,-1))
        self.assertEqual((bound(b,False),bound(b,True)),(2,3))


class Schur(unittest.TestCase):
    def test_two_level_on_exact_rational_cases(self):
        for i in range(1,32):
            with self.subTest(i=i),ctx.workprec(192):
                k=arb_mat([[4,i-16],[i-16,(i-16)**2+2]])
                result,lower=certify(k,arb_mat([[2]]))
                self.assertTrue(result['baseline']['positive'])
                actual=Fraction((i-16)**2+2)-Fraction((i-16)**2,4)
                self.assertLessEqual(lower[0,0].upper(),arb((actual.numerator,-(actual.denominator.bit_length()-1))))

    def test_archived_positive_prefix_cannot_replace_current_prefix(self):
        k=arb_mat([[arb((1,-1)),1],[1,arb((3,-1))]])
        result,lower=certify(k,arb_mat([[1]]))
        self.assertFalse(result['baseline']['positive'])
        self.assertEqual(lower[0,0],arb((-1,-1)))

    def test_full_rank_debit_keeps_or_drops_reduction(self):
        k=arb_mat([[2,1],[1,2]])
        ok,_=certify(k,arb_mat([[1]]),U=arb_mat([[arb((1,-2))],[arb((1,-3))]]))
        bad,_=certify(k,arb_mat([[1]]),U=arb_mat([[1],[3]]))
        self.assertTrue(ok['rank_reduction_applied'])
        self.assertTrue(bad['baseline']['positive'])
        self.assertFalse(bad['rank_reduction_applied'])

    def test_triangular_hash_and_rank_are_checked(self):
        valid={'schema':SCHEMA,'orientation':'upper','rows':[[['1',0],['1',-2]],[['0',0],['1',0]]]}
        blob=json.dumps(valid,sort_keys=True).encode()
        self.assertEqual(witness(blob,agg.digest(blob),2)[1,1],1)
        with self.assertRaisesRegex(ArithmeticError,'SHA-256'):
            witness(blob,'0'*64,2)
        valid['rows'][1][1]=['0',0]
        blob=json.dumps(valid,sort_keys=True).encode()
        with self.assertRaisesRegex(ArithmeticError,'singular'):
            witness(blob,agg.digest(blob),2)
