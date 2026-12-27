"""Tests independent of the stored R1 certificates."""

from fractions import Fraction as Q
from unittest.mock import patch
import unittest

from flint import ctx, arb, arb_mat
from certify import ball
from NUMERIA_V186S37.physical_probes import arch_log_pair
import recovery as m
import variational as v
import binetaudit as audit
import bridge as b


class MathTests(unittest.TestCase):
    def setUp(self):
        ctx.prec = 768
        self.width = Q(v.old_record(0)["head"]["width"])

    def test_real_moments(self):
        for k, expected in [(1, Q(1, 24)), (2, Q(1, 240)), (3, Q(1, 504))]:
            self.assertEqual(audit.moment(k), expected)
        self.assertEqual(audit.coefficient(1), Q(-1, 24))
        self.assertEqual(audit.coefficient(2), Q(-7, 960))
        for k in range(1, 21):
            self.assertEqual(audit.expansion(k)[0], audit.high_arch.expansion(k)[0])
            self.assertLess(audit.improved_constant(k), audit.legacy_constant(k))
        for k in (1, 10, 21, 22):
            audit.check_moment(k)
        with self.assertRaises(ArithmeticError):
            audit.improved_constant(21)

    def test_binet_samples(self):
        from flint import acb

        for t in (1, 2, 7, 32, 100, 242, 1000):
            for k in (1, 4, 12, 20):
                coeff, rem = audit.expansion(k)
                a = arb(t)
                exact = acb(arb(1) / 4, a / 2).digamma().real - (a / 2).log()
                approx = sum(
                    (ball(z) / a ** (2 * i) for i, z in enumerate(coeff, 1)), arb(0)
                )
                self.assertTrue(abs(exact - approx) < ball(rem) / a ** (2 * k + 2))

    def test_variational_identity(self):
        A = arb_mat([[4, 1], [1, 3]])
        rhs = arb_mat([[2], [-1]])
        c = arb(1)
        v.certify_floor(A, arb(2))
        for x in [arb_mat([[0], [0]]), arb_mat([[1], [1]]), A.solve(rhs).mid()]:
            lo, hi, _ = v.residual(A, rhs, c, x, arb(2))
            # rhs* A^-1 rhs = 20/11.
            exact = c - arb(20) / 11
            self.assertTrue(lo.union(hi).overlaps(exact))
            self.assertTrue(
                (c - 2 * v.dot(rhs, x) + v.quad(A, x) - exact).overlaps(
                    v.quad(A.inv(), rhs - A * x)
                )
            )
        with self.assertRaises(ArithmeticError):
            v.certify_floor(A, arb(3))
        with self.assertRaises(ArithmeticError):
            v.residual(A, rhs, c, rhs, arb(0))

    def test_coordinate_and_sign(self):
        M = arb_mat([[3, 1, -1], [1, 4, 2], [-1, 2, 5]])
        A, rhs, c = v.parts(M, 1)
        self.assertEqual(A, arb_mat([[3, -1], [-1, 5]]))
        self.assertEqual(rhs, arb_mat([[1], [2]]))
        self.assertEqual(c, 4)
        with m.configured():
            for p in (0, 1):
                V = arb_mat(20, 193)
                self.assertEqual(b.correct_boundary(V, self.width, p), 210)
                self.assertTrue(
                    V[0, 192] > 0 and V[19, 192].abs_lower() > 0 and V[19, 191] == 0
                )
                modes = list(range(386 + p, 394 + p, 2))
                extra = b.signed_rows(arb_mat(2, 4), 600, p, modes)
                for j, n in enumerate(modes):
                    self.assertTrue(
                        extra[0, j].overlaps(arch_log_pair(self.width, n, 1200 + p))
                    )
        self.assertEqual((b.H, b.BASE, b.STOP), (192, 192, 1024))

    def test_logarithmic_defect(self):
        with m.configured():
            for p in (0, 1):
                a = ball(self.width)
                gram = v.log_residual(self.width, p, 193, 600, 12)
                self.assertTrue(
                    b.blocks_positive(b.prefix(gram, 12), arb(0)) is not None
                )
                W = m.shifted_low(a, p, (2 * arb.pi()).log())
                for i in (0, 5, 17, 300):
                    for j in (0, 6, 11):
                        ex = arch_log_pair(
                            self.width, 2 * (193 + i) + p, 2 * (193 + j) + p
                        )
                        self.assertTrue((W[i, j] + gram[i, j]).overlaps(ex))

    def test_optimizer_against_scalar_squares(self):
        # Actual effective()/optimize(), with a one-dimensional block per type.
        # Check the unreduced quadratic at arbitrary trial coefficients too.
        def scalar(v):
            return arb_mat([[v]])

        with patch.multiple(m, H=1, J=1, S=2, LIFT=1, R=1):
            high = arb_mat([[2, -3, 1]])
            angular = arb_mat([[1, 4]])
            y = arb(1) / 2
            f = arb(8)
            a = (1 + y) / f
            beta = (1 + 1 / y) / f
            for sign in (-1, 1):
                data = m.Payload(
                    high.transpose() * high / 4,
                    scalar(5),
                    scalar(9),
                    scalar(4),
                    scalar(6 * sign),
                    angular.transpose() * angular,
                    scalar(-2),
                    scalar(2),
                    scalar(7),
                    scalar(3),
                    f,
                    arb(1) / 16,
                    {},
                )
                M, Y, _ = m.effective(data, y, 1, 1)
                N, _, _ = m.optimize(scalar(11), data, y, 1, 1)
                for x, u in [(1, -1), (2, 1), (-3, 2)]:
                    vec = arb_mat([[x], [u]])
                    optimum = -M.solve(Y * vec)
                    for w in [optimum, arb_mat([[-1], [2]])]:
                        t, z = w.entries()
                        direct = (
                            (11 - arb(1) / 16) * x * x
                            - 4 * x * u
                            + 7 * u * u
                            + 2 * u * (3 * t + 2 * z)
                            - 3 * t * t
                            - 5 * z * z
                            - (2 * x - 3 * t + z) ** 2 / 4
                            - a * (3 * x - sign * 2 * z) ** 2
                            - beta * (x + 4 * t) ** 2
                        )
                        self.assertTrue(
                            (v.quad(N, vec) - v.quad(M, w - optimum)).overlaps(direct)
                        )
                with self.assertRaises(ArithmeticError):
                    m.effective(data, arb(0), 1, 1)

    def test_signed_joint_exterior(self):
        # Scalar head, one low coordinate, one high and one exterior row.
        # R and the log residual are rank-one forms on the three rows.
        # Include both signs in the exterior by keeping distinct Young rows.
        for sign in (1, -1):
            C = arb_mat([[2, 0], [0, 3]])
            Z = arb_mat([[2, -1], [3, 1], [0, 4], [sign, 0]])
            V = arb_mat([[2], [1], [-2], [sign * 3]])
            W = arb_mat([[-1, 0, 0, 0], [0, 4, 0, 0], [0, 0, 5, 0], [0, 0, 0, 6]])
            full = b.stack(arb_mat([[9]]), V, W + Z * C.solve(Z.transpose()))
            cross = b.block(full, 2, 0, 3, 2)
            exact = b.prefix(full, 2) - cross.transpose() * b.block(
                full, 2, 2, 3, 3
            ).solve(cross)
            U = arb_mat([[1, 3, 1], [-2, 0, 4], [sign * 3, sign, 0]])
            B = U.transpose() * arb_mat([[4, 0, 0], [0, 5, 0], [0, 0, 6]]).solve(U)
            Y = arb_mat([[B[1, 0], -2], [B[2, 0], 1]])
            got = arb_mat([[9 - B[0, 0], 2], [2, -1]]) + Y.transpose() * (
                C + b.block(B, 1, 1, 2, 2)
            ).solve(Y)
            b.agree(got, exact)
            Y[0, 1] = 2
            wrong = arb_mat([[9 - B[0, 0], 2], [2, -1]]) + Y.transpose() * (
                C + b.block(B, 1, 1, 2, 2)
            ).solve(Y)
            self.assertFalse(wrong[0, 1].overlaps(exact[0, 1]))


if __name__ == "__main__":
    unittest.main()
