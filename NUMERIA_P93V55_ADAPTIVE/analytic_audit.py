"""Independent directed checks of the Fourier rows, Bessel caps and GL120."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json

from flint import acb, arb, ctx
from NUMERIA_P93V40.assembly import WIDTH
from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V53_KERNEL.tail_kernel import A_UP, bessel_upper


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def legendre_value(n, x):
    previous, current = acb(1), x
    if n == 0:
        return previous
    for k in range(1, n):
        previous, current = current, ((2*k+1)*x*current-k*previous)/(k+1)
    return current


def spherical_reference(x, n):
    return (arb.pi()/(2*x)).sqrt()*x.bessel_j(arb(2*n+1)/2)


def normalization():
    frequencies = (Fraction(1, 3), Fraction(7, 4), Fraction(19, 5))
    degrees = (0, 1, 2, 3, 6, 9)
    with ctx.workprec(384):
        a = ball(WIDTH)
        tolerance = arb(2)**-180
        limit = arb(2)**-150
        for t in frequencies:
            x = a*ball(t)
            positive_phase = acb(0, x)
            for n in degrees:
                direct = acb.integral(
                    lambda u, analytic: legendre_value(n, u)*(positive_phase*u).exp(),
                    acb(-1), acb(1), abs_tol=tolerance, rel_tol=tolerance,
                )*(a*(2*n+1)/2).sqrt()
                reference = acb(0, 1)**n*(2*a*(2*n+1)).sqrt()*spherical_reference(x, n)
                require(direct.overlaps(reference) and abs(direct-reference)<limit,
                        f"Fourier normalisation at degree {n}, frequency {t}")
    return {"frequencies_exact": [str(t) for t in frequencies], "degrees": list(degrees),
            "absolute_difference_upper_dyadic": ["1", -150],
            "precision_bits": 384, "samples": len(frequencies)*len(degrees)}


def bessel_checks():
    points = ("6195.5", "6238")
    samples = []
    for point in points:
        x = arb(point)
        orders = (int(x.floor().unique_fmpz()), 6300, 6363)
        with ctx.workprec(512):
            seq = bessels_at_point(x, 6363)
        with ctx.workprec(8192):
            for n in orders:
                y = spherical_reference(x, n)
                require(y.rel_accuracy_bits()>=3700 and seq[n].rel_accuracy_bits()>=480
                        and seq[n].overlaps(y), f"Bessel recurrence at {point}, degree {n}")
        samples.append({"x_exact": point, "degrees": list(orders)})
    endpoint = A_UP*4500
    ranks = (0, 4, 8, 16, 32)
    with ctx.workprec(8192):
        x = ball(endpoint)
        for r in ranks:
            n = 2*(3150+r)
            upper, _ = bessel_upper(n, endpoint)
            y = spherical_reference(x, n)
            require(y.rel_accuracy_bits()>=3700 and 0<y<ball(upper),
                    f"integer-directed Bessel endpoint for rank {r}")
    return {"recurrence_precision_bits": 512, "reference_precision_bits": 8192,
            "recurrence_relative_accuracy_floor_bits": 480,
            "reference_relative_accuracy_floor_bits": 3700,
            "recurrence_samples": samples,
            "endpoint_exact": str(endpoint), "endpoint_rank_samples": list(ranks)}


def gl120_bounds():
    """Check conservative Binet and integrand constants on two families of E4."""
    with ctx.workprec(384):
        a = ball(WIDTH)
        pi = arb.pi()
        rho = arb(4)
        near_length = arb(1)/4
        near_y = near_length*(rho-1/rho)/4
        far_y = arb(16)*(rho-1/rho)/4
        near_real = arb(1)/4-near_y/2
        far_real = arb(33)/4-far_y/2
        require(near_y == arb(15)/64 and near_real == arb(17)/128
                and far_y == 15 and far_real == arb(3)/4, "ellipse minimum real part")
        require(a<arb(3)/2, "support width")
        prime_pairs = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2),
                       (9, 3), (11, 11), (13, 13))
        mass = 2*sum((arb(p).log()/arb(q).sqrt() for q, p in prime_pairs), arb(0))
        require(mass<10, "prime mass")

        # The upper modulus 37/4 uses |z|<18 on the near ellipses.
        # The upper modulus 2264 uses |z|<4511 on the far ellipses.
        def digamma(real_floor, modulus_cap):
            log_bound = max((-real_floor.log()).upper(), arb(modulus_cap).log().upper())+pi/2
            return log_bound+1/(2*real_floor)+1/(12*real_floor**2)

        near_digamma = digamma(near_real, "9.25")
        far_digamma = digamma(far_real, 2264)+arb(16)/7
        require(near_digamma<13 and far_digamma<14, "complex digamma modulus")

        def integrand(dg, imag_bound):
            symbol = dg+pi.log()+2+10*(imag_bound*arb(13).log()).exp()
            return 3/pi*(3*imag_bound).exp()*symbol

        require(integrand(13, near_y)<10**4 and integrand(14, far_y)<10**41,
                "Gauss-Legendre analytic envelopes")
    prefactor = Fraction(16, 3*4**240)
    full_error = prefactor*(16*10**4+(4500-16)*10**41)
    last_error = prefactor*20*10**41
    return {"order": 120, "polynomial_degree_exact": 239, "bernstein_rho": 4,
            "panels": 345, "near_envelope": "10000", "far_envelope": str(10**41),
            "total_entry_error_exact": str(full_error),
            "merged_columns_entry_error_exact": str(last_error)}


def run():
    return {"schema": "NUMERIA.P93V55.ANALYTIC_AUDIT.1", "width_exact": str(WIDTH),
            "normalization": normalization(), "bessel": bessel_checks(),
            "quadrature": gl120_bounds()}


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    flags = parser.parse_args()
    result = run()
    if flags.verify:
        require(result == json.loads(flags.verify.read_text()), "analytic audit differs from replay")
        print(f"Verified {flags.verify}")
    else:
        flags.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
