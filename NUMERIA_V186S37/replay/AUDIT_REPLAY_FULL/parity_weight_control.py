"""Directed controls for spectral assembly on a finite positive band."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from flint import acb, arb, ctx


def rational_ball(value):
    p = Fraction(value)
    return arb(p.numerator) / p.denominator


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def enclosure(ball):
    def dyadic(point):
        mantissa, exponent = point.man_exp()
        return [str(mantissa), int(exponent)]
    return {
        "lower_dyadic": dyadic(ball.lower()),
        "upper_dyadic": dyadic(ball.upper()),
        "decimal_diagnostic": ball.str(18),
    }


def controls(a_exact):
    a = rational_ball(a_exact)
    left, right = Fraction(1), Fraction(2)
    midpoint, half_width = (left+right)/2, (right-left)/2
    center, jacobian = rational_ball(midpoint), rational_ball(half_width)
    root = rational_ball(Fraction(3, 5)).sqrt()
    canonical = [Fraction(5, 9), Fraction(8, 9), Fraction(5, 9)]
    for k in range(6):
        if k % 2:
            moment, integral = 0, 0
        else:
            moment = (canonical[0]+canonical[2])*Fraction(3, 5)**(k//2)
            if k == 0:
                moment += canonical[1]
            integral = Fraction(2, k+1)
        require(moment == integral, f"GL3 canonical moment {k}")
    mapped = [jacobian*rational_ball(weight) for weight in canonical]
    nodes = [center-jacobian*root, center, center+jacobian*root]
    require(all(w > 0 for w in mapped), "positive mapped weights")
    require((sum(mapped)-rational_ball(right-left)).contains(0), "mapped mass")
    scale_0, scale_1, scale_2 = [(k*a/arb.pi()).sqrt() for k in (2, 6, 10)]

    def transforms(t):
        z = a*t
        sine, cosine = z.sin(), z.cos()
        even_0 = scale_0*sine/z
        odd_1 = scale_1*(sine-z*cosine)/z**2
        even_2 = -scale_2*((3/z**2-1)*sine-3*cosine/z)/z
        return even_0, odd_1, even_2

    even = arb(0)
    odd = arb(0)
    even_2 = arb(0)
    mixed_one_sided_real = arb(0)
    mixed_two_sided = acb(0)
    same_parity_cross = arb(0)
    for t, w in zip(nodes, mapped, strict=True):
        c, s, d = transforms(t)
        plus, minus = acb(c, s), acb(c, -s)
        folded_norm = (abs(plus)**2+abs(minus)**2)/2
        require((folded_norm-c**2-s**2).contains(0), "paired frequency energy")
        mixed_two_sided += w*(acb(c)*acb(0, -s)+acb(c)*acb(0, s))/2
        even += w*c**2
        odd += w*s**2
        even_2 += w*d**2
        same_parity_cross += w*c*d
        mixed_one_sided_real += w*c*s
    require(mixed_two_sided.real.is_zero() and mixed_two_sided.imag.contains(0), "mixed parity vanishes")

    # Unit vector (e0-e1)/sqrt(2), with the two parity energies kept separate.
    quadrature = (even+odd)/2
    # Deliberate corruption: doubling the one-sided, real off-diagonal term.
    corrupted_cross = quadrature - 2*mixed_one_sided_real
    # Independently, in the even sector, use (e0+e2)/sqrt(2).
    # Deliberate corruption: remove the panel Jacobian from the off-diagonal
    # alone. Half-width=1/2, so the off-diagonal doubles.
    same_parity_quadrature = (even+even_2)/2 + same_parity_cross
    corrupted_jacobian = (even+even_2)/2 + same_parity_cross/jacobian

    # Interval enclosure of the original integral, independent of GL.
    # All integrands here have multiplier one on this finite frequency band.
    cells = 512
    step = (right-left)/cells
    interval = arb(0)
    even_interval = arb(0)
    for j in range(cells):
        t = arb(rational_ball(left+(j+Fraction(1, 2))*step), rational_ball(step/2))
        c, s, d = transforms(t)
        interval += rational_ball(step)*(c**2+s**2)/2
        even_interval += rational_ball(step)*(c+d)**2/2
    require(quadrature > 0 and same_parity_quadrature > 0, "positive quadrature controls")
    require(interval > 0 and even_interval > 0, "positive continuous controls")
    require(corrupted_cross < 0 and corrupted_jacobian < 0, "proxy sign reversal")
    return {
        "source": "independent test on multiplier-one band, not a historical S35/S36 rerun",
        "width_exact": str(a_exact),
        "band": [str(left), str(right)],
        "legendre_degrees": [0, 1, 2],
        "normalization": "orthonormal physical Legendre functions; positive-frequency cosine/sine normalized by sqrt(pi)",
        "mixed_test_rayleigh_vector": "(e0-e1)/sqrt(2)",
        "weight_test_rayleigh_vector": "(e0+e2)/sqrt(2)",
        "affine_GL3_weights_exact": [str(half_width*w) for w in canonical],
        "GL3_moments_verified_exactly": list(range(6)),
        "continuous_interval_cells": cells,
        "positive_continuous_rayleigh": enclosure(interval),
        "positive_GL3_rayleigh": enclosure(quadrature),
        "correct_mixed_parity_cross": enclosure(mixed_two_sided.real),
        "corrupted_mixed_parity_doubled_cross": enclosure(corrupted_cross),
        "positive_even_continuous_rayleigh": enclosure(even_interval),
        "positive_even_GL3_rayleigh": enclosure(same_parity_quadrature),
        "corrupted_even_cross_without_panel_Jacobian": enclosure(corrupted_jacobian),
        "S35_reproduced": False,
        "S36_reproduced": False,
        "L2_certified": False,
        "L3_certified": False,
        "RH_certified": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spatial", type=Path, help="S32 evidence/SPATIAL.json")
    parser.add_argument("--bits", type=int, default=192)
    args = parser.parse_args()
    require(args.bits >= 192, "precision must distinguish the witness signs")
    a_exact = Fraction(json.loads(args.spatial.read_text())["width_exact"])
    with ctx.workprec(args.bits):
        result = controls(a_exact)
    result["precision_bits"] = args.bits
    print(json.dumps(result, indent=2, sort_keys=True))
