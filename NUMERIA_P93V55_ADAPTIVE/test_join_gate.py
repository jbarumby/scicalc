"""Check the directed extension against matrices with exact signs."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from flint import arb, arb_mat, ctx

from . import progress as runner
from .budget import plan
from .gate import decode, gate
from .join_gate import shifted_schur
from .scan import write


class ShiftedSchurTests(unittest.TestCase):
    def test_ill_conditioned_leading_block_and_nonzero_cross(self):
        with ctx.workprec(512):
            floor = arb((1, -241))
            cross = floor/2
            matrix = arb_mat([[floor, 0, cross], [0, 2, 1], [cross, 1, 3]])
            proof = shifted_schur(matrix, 2, (1, -241))
            self.assertEqual(proof["status"], "certified")
            self.assertEqual(decode(proof["whole_head_floor_lower_dyadic"]), floor/2)
            self.assertEqual(proof["small_gate"]["prefixes"][0]["size"], 1)

    def test_insufficient_small_complement_is_inconclusive(self):
        result = shifted_schur(arb_mat([[2, 2], [2, 2]]), 1, (2, 0))
        self.assertEqual(result["status"], "inconclusive_shifted_schur")
        self.assertNotIn("whole_head_floor_lower_dyadic", result)

    def test_requires_a_positive_floor_and_a_nontrivial_cut(self):
        matrix = arb_mat([[2, 1], [1, 2]])
        for cut, floor in ((0, (1, 0)), (2, (1, 0)), (1, (0, 0))):
            with self.subTest(cut=cut, floor=floor), self.assertRaises(ValueError):
                shifted_schur(matrix, cut, floor)

    def test_progress_restores_a_proved_stage_and_extends_only_new_blocks(self):
        with TemporaryDirectory() as name, ctx.workprec(512):
            directory = Path(name)
            prefix = arb_mat([[3, 0], [0, 3]])
            extended = arb_mat([[3, 0, 1], [0, 3, 1], [1, 1, 3]])
            data = plan()
            _, checkpoint = runner.save_stage(directory, data, 0, 512, (prefix, prefix), (prefix, prefix))
            sector = gate(prefix, arb_mat(2, 0), arb(1))
            proof = directory/"stage_2.json"
            write(proof, {"modes": 2, "certified": True, "checkpoint": checkpoint,
                          "sectors": [{"parity": p, **sector} for p in (0, 1)]})
            resume = directory/checkpoint["file"], checkpoint["data_sha256"], 2
            out = directory/"results"
            with (patch.object(runner, "CHECKPOINTS", (2, 3)),
                  patch.object(runner, "plan", return_value=data),
                  patch.object(runner, "assemble_directional_base", return_value=((extended, extended), {})) as base,
                  patch.object(runner, "assemble_head", return_value=((extended, extended), 0)) as assemble):
                self.assertTrue(runner.progress(3, 0, 512, out, directory, resume=resume, resume_proof=proof))
            base.assert_called_once()
            self.assertEqual(base.call_args.args[0], 3)
            self.assertEqual(assemble.call_args.kwargs["previous"][0].nrows(), 2)
            evidence = json.loads((out/"progression.json").read_text())
            self.assertEqual([s["modes"] for s in evidence["stages"]], [3])
            final = evidence["stages"][0]
            self.assertEqual(final["leading_stage_sha256"], sha256(proof.read_bytes()).hexdigest())
            self.assertEqual(final["leading_checkpoint_data_sha256"], checkpoint["data_sha256"])
            self.assertTrue(all(s["method"] == "shifted_schur_extension" for s in final["sectors"]))
