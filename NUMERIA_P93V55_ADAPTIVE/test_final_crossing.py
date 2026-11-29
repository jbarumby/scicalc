"""Tests for closure refusal and authenticated proof structure."""

from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from . import final_crossing as closure


PARTIAL = Path(__file__).with_name("certificates") / "progression.json"
PARTIAL_SHA = "dd6a2d259aae3b3146ef1d5646d0fedcebecc1f4d90f0db45eaecd1094555460"
STAGE_2500 = Path(__file__).with_name("evidence") / "v55-2500" / "stage_2500.json"
STAGE_2500_SHA = "bd4bf2bfd4cc8cff72e7495a48d37378be2663829f7835a14d38264ff75c3602"


def stage_sha(stage):
    return sha256((json.dumps(stage, indent=2) + "\n").encode()).hexdigest()


class CrossingTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = closure.plan()
        cls.quadrature = closure._references()["quadrature"]["quadrature"]
        raw = closure.authenticated_json(PARTIAL, PARTIAL_SHA)
        stage = raw["stages"][-1]
        stage["modes"] = closure.CUT
        stage["metadata"]["quadrature_entry_error_exact"] = cls.quadrature["total_entry_error_exact"]
        stage["checkpoint"]["context"] = closure.checkpoint_context(cls.data, closure.CUT, 0, 512)
        stage["checkpoint"]["file"] = f"head-{closure.CUT}-rank-0-p512.gz"
        for sector in stage["sectors"]:
            sector["dimension"] = closure.CUT
        raw.update(stages=[stage], head_at_cut_certified=True)
        cls.synthetic = raw

    def _validate(self, record, *, origin=None):
        return closure.validate_progression(record, self.data, self.quadrature, origin=origin)

    def _stage(self, modes):
        stage = deepcopy(self.synthetic["stages"][0])
        stage["modes"] = modes
        stage["checkpoint"].update(context=closure.checkpoint_context(self.data, modes, 0, 512),
                                   file=f"head-{modes}-rank-0-p512.gz")
        for row in stage["sectors"]:
            row.update(dimension=modes, whole_head_floor_lower_dyadic=["1", -220],
                       residual_head_floor_lower_dyadic=["1", -220])
        return stage

    def test_refuses_the_authenticated_partial_run_before_replay(self):
        with patch.object(closure, "plan", side_effect=AssertionError("unexpected plan replay")):
            with self.assertRaisesRegex(closure.CrossingRefused, "full 3150-mode"):
                closure.verify(PARTIAL, PARTIAL_SHA)

    def test_requires_an_external_matching_digest(self):
        with self.assertRaisesRegex(closure.CrossingRefused, "trusted raw SHA-256"):
            closure.verify(PARTIAL, "")
        with self.assertRaisesRegex(closure.CrossingRefused, "SHA-256 mismatch"):
            closure.verify(PARTIAL, "f" * 64)

    def test_rejects_ambiguous_authenticated_json(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "proof.json"
            for contents in (b'{"cut":3150,"cut":3150}', b'{"proof":NaN}'):
                with self.subTest(contents=contents):
                    path.write_bytes(contents)
                    with self.assertRaises(closure.CrossingRefused):
                        closure.authenticated_json(path, sha256(contents).hexdigest())

    def test_accepts_direct_sector_shape_without_claiming_a_matrix_replay(self):
        bits, checkpoint, heads = self._validate(self.synthetic)
        self.assertEqual(bits, 512)
        self.assertEqual(checkpoint["context"]["cut"], 3150)
        self.assertEqual([row["parity"] for row in heads], [0, 1])
        self.assertTrue(all(row["method"] == "full_congruence" for row in heads))

    def test_refuses_one_parity_or_wrong_cut_or_budget(self):
        for variant in ("one_parity", "wrong_cut", "wrong_budget", "flag_only"):
            record = deepcopy(self.synthetic)
            with self.subTest(variant=variant):
                if variant == "one_parity":
                    record["stages"][-1]["sectors"].pop()
                elif variant == "wrong_cut":
                    record["stages"][-1]["modes"] = 3000
                elif variant == "wrong_budget":
                    record["analytic_budget_sha256"] = "f" * 64
                else:
                    record["stages"] = []
                with self.assertRaises(closure.CrossingRefused):
                    self._validate(record)

    def test_rejects_checkpoint_and_quadrature_mutations(self):
        for kind in ("plan", "checkpoint", "base_error", "chord_error"):
            with self.subTest(kind=kind):
                record = deepcopy(self.synthetic)
                target = record["stages"][-1]
                if kind == "plan":
                    target["checkpoint"]["context"]["plan_sha256"] = "f" * 64
                elif kind == "checkpoint":
                    target["checkpoint"]["data_sha256"] = "unknown"
                elif kind == "base_error":
                    target["metadata"]["quadrature_entry_error_exact"] = "0"
                else:
                    target["signed_new_columns_remainder"] = "0"
                with self.assertRaises(closure.CrossingRefused):
                    self._validate(record)

    def test_rejects_nonpositive_noninteger_or_inconclusive_sector(self):
        for key, value in (
            ("whole_head_floor_lower_dyadic", ["0", 0]),
            ("whole_head_floor_lower_dyadic", ["-1", -1000]),
            ("whole_head_floor_lower_dyadic", [1, -1000]),
            ("whole_head_floor_lower_dyadic", ["1", False]),
            ("rank", False),
            ("status", "inconclusive_residual_head"),
        ):
            with self.subTest(key=key, value=value):
                record = deepcopy(self.synthetic)
                record["stages"][-1]["sectors"][1][key] = value
                with self.assertRaises(closure.CrossingRefused):
                    self._validate(record)

    def test_accepts_a_consistent_shifted_schur_floor(self):
        record = deepcopy(self.synthetic)
        stage = record["stages"][-1]
        prior = self._stage(3000)
        prior["checkpoint"]["data_sha256"] = "a" * 64
        origin = {"stage": prior, "stage_sha256": stage_sha(prior)}
        stage.update(leading_checkpoint_data_sha256="a" * 64, leading_stage_sha256=origin["stage_sha256"],
                     resumed_data_sha256="a" * 64)
        sector = stage["sectors"][0]
        sector.update(method="shifted_schur_extension", leading_modes=3000,
                      leading_floor_lower_dyadic=["1", -220], shift_dyadic=["1", -221],
                      small_gate={"status": "certified", "prefixes": [
                          {"size": 150, "certified": True, "row_margin_lower_dyadic": ["1", -20]},
                      ]},
                      approximation_residual_frobenius_squared_upper_dyadic=["1", -400],
                      whole_head_floor_lower_dyadic=["1", -221])
        self.assertEqual(self._validate(record, origin=origin)[2][0]["method"], "shifted_schur_extension")
        with self.assertRaisesRegex(closure.CrossingRefused, "needs resumed_from"):
            self._validate(record)
        unlinked = deepcopy(record)
        unlinked["stages"][0]["resumed_data_sha256"] = "d" * 64
        with self.assertRaisesRegex(closure.CrossingRefused, "resumed checkpoint"):
            self._validate(unlinked, origin=origin)
        for key, value in (("size", 149), ("row_margin_lower_dyadic", ["0", 0])):
            wrong = deepcopy(record)
            wrong["stages"][0]["sectors"][0]["small_gate"]["prefixes"][0][key] = value
            with self.assertRaises(closure.CrossingRefused):
                self._validate(wrong, origin=origin)
        sector["whole_head_floor_lower_dyadic"] = ["1", -220]
        with self.assertRaisesRegex(closure.CrossingRefused, "inconsistent shifted"):
            self._validate(record, origin=origin)

    def test_loads_and_binds_the_actual_2500_predecessor_implicitly(self):
        prior = closure.authenticated_json(STAGE_2500, STAGE_2500_SHA)
        record = deepcopy(self.synthetic)
        first, second = self._stage(2750), self._stage(3000)
        first.update(leading_stage_sha256=STAGE_2500_SHA,
                     leading_checkpoint_data_sha256=prior["checkpoint"]["data_sha256"],
                     resumed_data_sha256=prior["checkpoint"]["data_sha256"])
        for sector, old in zip(first["sectors"], prior["sectors"], strict=True):
            floor = old["whole_head_floor_lower_dyadic"]
            shift = [floor[0], floor[1] - 1]
            sector.update(method="shifted_schur_extension", leading_modes=2500,
                          leading_floor_lower_dyadic=floor, shift_dyadic=shift,
                          whole_head_floor_lower_dyadic=shift,
                          approximation_residual_frobenius_squared_upper_dyadic=["0", 0],
                          small_gate={"status": "certified", "prefixes": [{
                              "size": 250, "certified": True, "row_margin_lower_dyadic": ["1", -20],
                          }]})
        record["stages"] = [first, second, *record["stages"]]
        origin = {"stage_sha256": STAGE_2500_SHA, "stage": prior}
        with TemporaryDirectory() as folder:
            progression = Path(folder) / "progression.json"
            sidecar = progression.with_name("resumed_from.json")
            raw = (json.dumps(record, indent=2) + "\n").encode()
            progression.write_bytes(raw)
            checksum = sha256(raw).hexdigest()
            with self.assertRaisesRegex(closure.CrossingRefused, "needs resumed_from"):
                closure.verify(progression, checksum)
            sidecar.write_text(json.dumps(origin), encoding="utf-8")
            with patch.object(closure, "analytic_hypotheses", return_value={}):
                proof = closure.verify(progression, checksum)
            self.assertEqual(proof["resumed_from"]["modes"], 2500)
            self.assertEqual(proof["resumed_from"]["stage_sha256"], STAGE_2500_SHA)
            self.assertEqual(set(proof["resumed_from"]["head_floors_lower_dyadic"]), {"0", "1"})
            origin["stage"]["sectors"][1]["whole_head_floor_lower_dyadic"] = ["0", 0]
            sidecar.write_text(json.dumps(origin), encoding="utf-8")
            with self.assertRaisesRegex(closure.CrossingRefused, "predecessor stage SHA-256"):
                closure.verify(progression, checksum)

    def test_links_shifted_floor_to_the_previous_stage_when_present(self):
        record = deepcopy(self.synthetic)
        last = record["stages"][0]
        prior = deepcopy(last)
        prior["modes"] = 3000
        prior["checkpoint"].update(context=closure.checkpoint_context(self.data, 3000, 0, 512),
                                   file="head-3000-rank-0-p512.gz", data_sha256="a" * 64)
        for sector in prior["sectors"]:
            sector.update(dimension=3000, whole_head_floor_lower_dyadic=["1", -220],
                          residual_head_floor_lower_dyadic=["1", -220])
        last.update(leading_checkpoint_data_sha256="a" * 64, leading_stage_sha256=
                    sha256((json.dumps(prior, indent=2) + "\n").encode()).hexdigest())
        last["sectors"][0].update(method="shifted_schur_extension", leading_modes=3000,
                                  leading_floor_lower_dyadic=["1", -220], shift_dyadic=["1", -221],
                                  small_gate={"status": "certified", "prefixes": [{
                                      "size": 150, "certified": True, "row_margin_lower_dyadic": ["1", -20],
                                  }]},
                                  approximation_residual_frobenius_squared_upper_dyadic=["1", -400],
                                  whole_head_floor_lower_dyadic=["1", -221])
        record["stages"].insert(0, prior)
        self.assertEqual(self._validate(record)[2][0]["method"], "shifted_schur_extension")
        last["sectors"][0].update(leading_floor_lower_dyadic=["1", -219], shift_dyadic=["1", -220],
                                  whole_head_floor_lower_dyadic=["1", -220])
        with self.assertRaisesRegex(closure.CrossingRefused, "previous stage"):
            self._validate(record)
