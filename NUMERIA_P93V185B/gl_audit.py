"""Independent Arb checks for GL144 and selected historical raw integrands."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from flint import acb, arb, ctx, fmpq

from NUMERIA_P93V183.audit import report_chain
from NUMERIA_P93V183.beta import historical_beta
from NUMERIA_P93V185B.chain import check_report_coverage
from NUMERIA_P93V85 import prime23
from NUMERIA_P93V91.joint import bessel_row

ROOT = Path(__file__).resolve().parents[1]
PRECISION = 768
ORDER = 144
UPPER_WIDTH = F(196, 125)
PRIMES = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2), (9, 3),
          (11, 11), (13, 13), (16, 2), (17, 17), (19, 19))
BANDS = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
CAPS = 100, 10**41
BERNOULLI = tuple(map(F, ("1/6", "-1/30", "1/42", "-1/30", "5/66",
                          "-691/2730", "7/6", "-3617/510", "43867/798")))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(fmpq(value.numerator, value.denominator))


def dyadic(point):
    m, e = point.man_exp()
    return [str(m), int(e)]


def panels():
    cuts = sorted({*(F(i, 4) for i in range(65)), *range(16, 4500, 16), *BANDS})
    return tuple(zip(cuts, cuts[1:]))


def envelope(a, terms):
    """Bound the analytic part on all historical Bernstein ellipses rho=4."""
    volumes = [F(0), F(0)]
    maxima = [arb(0), arb(0)]
    for lo, hi in panels():
        length = F(hi-lo)
        height, rim = 15*length/16, 9*length/16
        category = int(lo >= 16)
        shift = 8*category
        real_min = F(1, 4)+shift-height/2
        require(real_min > 0 and (not shift or lo > rim), "ellipse hits digamma pole")
        modulus = F(1, 4)+shift+(hi+rim+height)/2
        x, y = ball(real_min), ball(height)
        log_bounds = max(ball(modulus).log().upper(), (-x.log()).upper())+arb.pi()/2
        psi = log_bounds+1/(2*x)+1/(12*x*x)
        if shift:
            psi += ball(2*shift/(lo-rim))
        symbol = psi+arb.pi().log()+2+sum(
            (coefficient*(frequency*y).cosh() for frequency, coefficient in terms), arb(0)
        )
        kernel = 2*a/arb.pi()*(2*a*y).exp()
        bound = (kernel*symbol).upper()
        require(bound < CAPS[category] and kernel < CAPS[category], f"failed ellipse {lo}..{hi}")
        maxima[category] = max(maxima[category], bound)
        volumes[category] += length
    error = sum((16*length*cap/F(3*4**(2*ORDER))
                 for length, cap in zip(volumes, CAPS, strict=True)), F(0))
    require(len(panels()) == 349 and volumes == [16, 4484], "invalid panel coverage")
    return error, maxima


def binet_real(z):
    """Enclose Re digamma via Binet with an independent finite expansion."""
    shift = 128
    w = z+shift
    terms = BERNOULLI[:-1]
    value = w.log()-1/(2*w)
    for k, number in enumerate(terms, 1):
        value -= ball(number/(2*k))/w**(2*k)
    for k in range(shift):
        value -= 1/(z+k)
    # |(w+it)(w-it)| >= Re(w)^2 for real t.
    remainder = ball(abs(BERNOULLI[-1])/(2*len(BERNOULLI))) / (
        w.real**2*abs(w)**(2*len(terms))
    )
    return value.real+arb(0, remainder.upper())


def raw_responses(a, t, parity):
    """Independent cylindrical J formula for selected Legendre degrees."""
    degrees = [parity+n for n in (0, 1198, 1200, 1298)]
    x = a*t
    return [
        (-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt()
        *(arb.pi()/(2*x)).sqrt()*x.bessel_j(arb(n)+arb(1)/2)
        for n in degrees
    ], degrees


def inspect_node(a, nodes, panel_index, node_index, terms, betas):
    lo, hi = panels()[panel_index]
    band = next(i for i, (l, r) in enumerate(zip(BANDS, BANDS[1:])) if l <= lo < hi <= r)
    x, weight = nodes[node_index]
    t = ball(F(lo+hi, 2))+ball(F(hi-lo, 2))*x
    z = acb(arb(1)/4, t/2)
    direct, independent = z.digamma().real, binet_real(z)
    require(independent.overlaps(direct), "digamma Binet check")
    require(independent.rad() < ball(F(1, 10**38)), "Binet ball too wide")
    oscillation = sum((c*(f*t).cos() for f, c in terms), arb(0))
    subtraction = arb.pi().log()+2+oscillation+ball(betas[band])
    first, second = direct-subtraction, independent-subtraction
    historical = bessel_row(a, t, 650)
    products = 0
    for parity in (0, 1):
        values, degrees = raw_responses(a, t, parity)
        original = [historical[parity][n//2] for n in degrees]
        for lhs, rhs in zip(values, original, strict=True):
            require(lhs.overlaps(rhs), "Fourier–Legendre response mismatch")
        # Raw products only. Nothing here binds U, J, R or archived C and D.
        for i, left in enumerate(values):
            for j in range(i+1):
                w = ball(F(hi-lo, 2))*weight
                new = w*second*left*values[j]
                old = w*first*original[i]*original[j]
                require(new.overlaps(old), "raw GL integrand mismatch")
                products += 1
    return products


def audit():
    with ctx.workprec(PRECISION):
        require(prime23.PRIME_TERMS == PRIMES, "prime-power list mismatch")
        width = prime23.trial_width()
        require(width < UPPER_WIDTH, "historical width premise")
        a = ball(width)
        terms = [(arb(q).log(), 2*arb(p).log()/arb(q).sqrt()) for q, p in PRIMES]
        beta_report = historical_beta(replay_source=True)
        betas = tuple(F(row["beta_exact"]) for row in beta_report["bands"])
        regular, maxima = envelope(ball(UPPER_WIDTH), terms)
        old = prime23.quadrature(prime23.prime_terms())
        require(regular == F(old["entry_error_upper_exact"])/4**48, "historical GL allowance")
        nodes = [arb.legendre_p_root(ORDER, i, weight=True) for i in range(ORDER)]
        require(all(w > 0 for _, w in nodes), "nonpositive GL weight")
        require(sum((w for _, w in nodes), arb(0)).contains(2), "GL weight sum")
        products = sum(inspect_node(a, nodes, panel, node, terms, betas)
                       for panel in (109, 333) for node in (0, 71, 143))
        return {
            "archive_v185a_available": False,
            "historical_endpoint_additions_replayed": 0,
            "historical_report_hash_links_verified": len(report_chain(ROOT)),
            "published_increment_pins": check_report_coverage(ROOT),
            "arb_bits": PRECISION,
            "panels_in_gl144_envelope": len(panels()),
            "raw_integrand_products_checked": products,
            "nodes_checked": 6,
            "panel_ids": [109, 333],
            "regular_gl_error_exact": str(regular),
            "directional_gl_error_exact": str(regular*max(betas)),
            "verified_modulus_upper_dyadic": [dyadic(x) for x in maxima],
            "archived_integrands_matched": False,
            "head650_release": False,
            "crossing_certified": False,
            "RH_certified": False,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), sort_keys=True, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
