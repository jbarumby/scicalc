import json
from fractions import Fraction as F
from pathlib import Path
import unittest

from NUMERIA_V186S37.physical_probes import correlation_polynomial
from .correlation import correlation
from .geometry import lattice, metric_floor

HERE=Path(__file__).resolve().parent


class S42(unittest.TestCase):
    def test_exact_polynomial_cross_check(self):
        pairs=[(i,j) for i in range(9) for j in range(9)]
        pairs.extend([(17,21),(31,31),(37,39)])
        for i,j in pairs:
            self.assertEqual(correlation(i,j),correlation_polynomial(i,j))

    def test_high_degree_boundary_conditions(self):
        for i,j in ((62,62),(61,63),(62,60),(63,63)):
            p=correlation(i,j)
            self.assertEqual(p[0],F(2*int(i==j),2*i+1))
            self.assertEqual(sum(x*2**k for k,x in enumerate(p)),0)

    def test_outward_grid_with_negative_endpoint(self):
        self.assertEqual(lattice(((-3,-769),(7,-770))),(-2,2))
        test=[[(0,0)]*12 for _ in range(400)]
        self.assertEqual(metric_floor(test),1<<1536)

    def test_progression_and_geometry_gates(self):
        d=json.loads((HERE/"SCHUR_PROGRESS.json").read_bytes())
        j=json.loads((HERE/"HISTORICAL_GEOMETRY.json").read_bytes())
        self.assertEqual(d["cut_per_parity"],1050)
        for r,base,end in zip(d["parities"],(-85,-80),(-148,-138),strict=True):
            self.assertEqual(r["largest_certified"],32)
            self.assertEqual([x["head_modes"] for x in r["results"]],[16,20,24,28,32])
            self.assertTrue(all(x["status"]=="certified" for x in r["results"]))
            self.assertEqual(r["results"][0]["Schur_floor_dyadic"],["1",base])
            self.assertEqual(r["results"][-1]["Schur_floor_dyadic"],["1",end])
        self.assertEqual(sum(x["J400_contains_J3600"] for x in j["results"]),9600)
        for ledger in [d,j]:
            for flag in ["L2_certified","L3_certified","RH_certified"]:
                self.assertIs(ledger[flag],False)
