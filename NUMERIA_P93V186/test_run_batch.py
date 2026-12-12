"""Exact geometry, signed blocking and checkpoint checks for the V186 runner."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from flint import arb, arb_mat, ctx

from . import run_batch


class BatchTests(TestCase):
    def test_panel_geometry_and_rational_reciprocal_remainder(self):
        grid = run_batch.panel_schedule()
        self.assertEqual(len(grid),349)
        self.assertEqual(grid[144],(1264,1280,2))
        self.assertEqual(grid[145],(1280,1296,2))
        with ctx.workprec(192):
            t = arb(3)/4
            full = t/(1-t)
            remainder = t**5/(1-t)
            value = run_batch._eval(t,[arb(1)]*4,arb(0,remainder))
            self.assertTrue(value.contains(full))

    def test_signed_blocked_and_unblocked_gram_agree(self):
        with patch.multiple(run_batch,OLD=2,NEW=1,ORDER=3):
            new = [[arb(1),arb(2),arb(-1)] for _ in range(2)]
            diagonal = [[arb(2),arb(-2),arb(-3)] for _ in range(2)]
            prior = [[arb(1),arb(4),arb(2),arb(2),arb(3),arb(1)] for _ in range(2)]
            d,b = run_batch.blocked_grams(new,diagonal,prior,2)
            other = run_batch.blocked_grams(new,diagonal,prior,3)
            self.assertEqual((d,b),other)
            self.assertEqual(d[0],arb_mat([[1]]))
            self.assertEqual(b[0],arb_mat([[-11],[1]]))

    def test_checkpoint_hash_guard(self):
        with TemporaryDirectory() as tmp, patch.multiple(run_batch,OLD=2,NEW=1):
            out = Path(tmp)
            path,pin = run_batch.artifact_paths(out,144)
            context = {'panel':144,'backend':'cylindrical'}
            payload = {'context':context,'B':[[[0],[0]],[[0],[0]]],'D':[[[0]],[[0]]],'C':[],
                       'full_panel':True,'archive_containment_verified':False}
            raw = run_batch.pack(payload)
            path.write_bytes(raw)
            with self.assertRaisesRegex(ArithmeticError,'incomplete'):
                run_batch.import_checkpoint(path,pin,context)
            h = run_batch.digest(raw)
            pin.write_text(h+'\n')
            self.assertEqual(run_batch.import_checkpoint(path,pin,context),h)
            path.write_bytes(json.dumps(payload).encode())
            with self.assertRaisesRegex(ArithmeticError,'checkpoint SHA'):
                run_batch.import_checkpoint(path,pin,context)
