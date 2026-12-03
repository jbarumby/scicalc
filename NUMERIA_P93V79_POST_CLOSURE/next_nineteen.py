"""Feasibility bounds for a new eleven-term baseline and the prime-19 edge."""

from fractions import Fraction

from flint import acb, arb, ctx

from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V76.stability import P, log


def ball(number):
    number = Fraction(number)
    return arb(number.numerator) / number.denominator


def feasibility():
    lower, upper = log(19)
    scale = 10**90
    target = (upper/2 + Fraction(1, 4*10**76))*scale
    width = Fraction(-(-target.numerator//target.denominator), scale)
    width_cap = Fraction(1473, 1000)
    if not upper < 2*width < log(23)[0] or not width < width_cap or not 2*width-lower < Fraction(1, 10**76):
        raise ArithmeticError("trial width must activate 19 only")
    ten_term_plus_17 = P + ((17, 17),)
    omega, old_omega, table_stop, cut, t = 50_000_000, 10_000_000, 6_000_000, 3450, 4500
    rho = Fraction(5, 4)
    with ctx.workprec(512):
        roots = sum((2*arb(p).log()/arb(q).sqrt() for q, p in ten_term_plus_17), arb(0))
        kappa, eta = arb(19).log()/arb(19).sqrt(), ball(Fraction(8, 15))

        def slack(frequency):
            x = arb(frequency)
            return (x/(2*arb.pi())).log()-2/x**2-1/(3*x)-roots-2

        charge = kappa*(1+1/eta)
        old_edge_slack = slack(old_omega)-charge
        new_edge_slack = slack(omega)-charge
        no_deficit_tail = slack(table_stop)
        if not (old_edge_slack < 0 and new_edge_slack > 0 and no_deficit_tail > 0):
            raise ArithmeticError("directed edge or eventual deficit feasibility did not close")
        delta = 2*ball(width)-arb(19).log()
        gamma = 4*kappa*(1+eta)*delta
        epsilon = gamma*delta**2*arb(omega)**3/(9*arb.pi())

        # Re(psi(1/4+it/2)) increases on t >= 0 by the digamma series.
        lo = -(arb(1)/4).digamma()+arb.pi().log()+2+roots
        hi = acb(arb(1)/4, arb(t)/2).digamma().real-arb.pi().log()-2+roots
        if not (lo < 20 and hi < 20):
            raise ArithmeticError("low multiplier cap did not close")
        # An exponential Chebyshev truncation of degree 2*cut-1 bounds
        # the L2 projection residual onto all larger Legendre degrees.
        a = ball(width_cap)
        tail = (8*a*t/arb.pi()) * (a*t*ball(rho-1/rho)).exp() * ball(rho**(-4*cut)/(1-1/rho)**2)
        if not (tail > 0 and tail < ball(Fraction(1, 10**34))):
            raise ArithmeticError("trial concentration cap did not close")
        return {
            "schema": "NUMERIA.P93V79.PRIME19_PREFLIGHT.1", "trial_half_width_exact": str(width),
            "width_cap_exact": str(width_cap), "relative_step_from_v78_not_used": True,
            "regular_prime_powers": [q for q, _ in ten_term_plus_17], "new_edge_prime_power": 19,
            "edge_cutoff": omega, "eventual_unlocalized_deficit_stop": table_stop,
            "old_cutoff_binet_slack_upper_dyadic": dyadic(old_edge_slack.upper()),
            "edge_binet_slack_lower_dyadic": dyadic(new_edge_slack.lower()),
            "eventual_no_deficit_slack_lower_dyadic": dyadic(no_deficit_tail.lower()),
            "edge_gamma_upper_dyadic": dyadic(gamma.upper()), "edge_epsilon_upper_dyadic": dyadic(epsilon.upper()),
            "low_frequency_cutoff": t, "low_symbol_absolute_bound": 20,
            "test_cut_per_parity": cut, "bernstein_rho_exact": str(rho),
            "concentration_upper_dyadic": dyadic(tail.upper()),
            "pending": ["certified eleven-term deficit table including gaps", "positive localization reserve",
                        "new GL analyticity and error analysis", "both numerical heads at the new width"],
            "crossing_certified": False,
        }
