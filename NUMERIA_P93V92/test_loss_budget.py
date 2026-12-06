import unittest
from flint import arb, ctx

from NUMERIA_P93V40.transfer import dyadic
from .loss_budget import scalar_loss_ledger


class LossBudgetTests(unittest.TestCase):
    def test_components_dominate_unchanged_legacy_expression(self):
        with ctx.workprec(256):
            ordinary = arb(1) / 2**80
            low = arb(3) / 2**90
            exceptional = arb(5) / 2**100
            epsilon = arb(7) / 2**110
            exterior = arb(11) / 2**120
            pole = arb(13) / 2**130
            d = 24 + 12
            legacy = (d * (ordinary + low) + exceptional + epsilon + exterior + pole).upper()
            record = scalar_loss_ledger(24, 12, ordinary, low, exceptional,
                                        epsilon, exterior, pole)
            self.assertEqual(record["joint_dimension"], d)
            self.assertEqual(record["legacy_loss_upper_dyadic"], dyadic(legacy))
            self.assertEqual(record["component_sum_dominates_legacy_loss"], True)
            self.assertEqual(record["directional_Loewner_certificate"], False)
            self.assertEqual(set(record["components_upper_dyadic"]), {
                "ordinary_GL_times_dimension",
                "low_frequency_GL_times_dimension",
                "exceptional_interpolation",
                "epsilon_global_budget",
                "exterior_schur_cap",
                "pole_tail",
            })

    def test_rejects_negative_dimension(self):
        with self.assertRaises(ValueError):
            scalar_loss_ledger(-1, 2, *(arb(1) for _ in range(6)))


if __name__ == "__main__":
    unittest.main()
