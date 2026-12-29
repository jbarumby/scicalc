"""Finite arithmetic statistic A(T) in EXTENSION.md. No zeros are inputs."""

from flint import ctx, arb
from strip194 import BITS, prime_powers, require, enclosure


def audit():
    with ctx.workprec(BITS):
        L = arb(161) / 100
        powers = prime_powers(arb(12))
        # Keep the successor in the quadrature weight even when it lies beyond T.
        nodes = []
        total = [arb(0)]
        linear = [arb(0)]
        for q, (u, c) in powers:
            total.append(total[-1] + c)
            linear.append(linear[-1] + c * u)
            for s in (-1, 1):
                x = u + s * L
                if x > L and x < 12 - L:
                    nodes.append((x, q, s))
                else:
                    require(x < L or x > 12 - L, "node at boundary")
        nodes.sort(key=lambda v: v[0].mid())
        require(
            nodes[-1][0] > 10 and all(u[0] < v[0] for u, v in zip(nodes, nodes[1:])),
            "strict knots",
        )
        t = [0, 0, 0]

        def position(j, threshold, q, s):
            i = t[j]
            while i < len(powers):
                k, (u, _) = powers[i]
                if k == q and j - 1 + s == 0:
                    # The triangular coefficient vanishes at this endpoint.
                    require(u.overlaps(threshold), "symbolic threshold")
                    break
                if u > threshold:
                    break
                require(u < threshold, "ambiguous threshold")
                i += 1
            t[j] = i
            return i

        H = 16 * (L / 4).sinh() ** 2 / L
        last = L
        P = arb(0)
        count = 0
        positive = 0
        results = []
        for T in range(2, 11):
            while nodes[count][0] < T:
                x, q, s = nodes[count]
                nxt = nodes[count + 1][0]
                require(nxt + L < 12, "unseen knots")
                i, j, k = (position(h, x + (h - 1) * L, q, s) for h in range(3))
                require(i <= j <= k, "prefix split")
                # Two affine halves, evaluated by prefix sums of c and u*c.
                left = (linear[j] - linear[i]) + (L - x) * (total[j] - total[i])
                right = (L + x) * (total[k] - total[j]) - (linear[k] - linear[j])
                B = H * (x / 2).exp() - (left + right) / L
                require(B > 0 or B < 0, "unresolved sign")
                if B > 0:
                    P += B * (nxt - last) / 2
                    positive += 1
                count += 1
                last = x
            require(last < T < nodes[count][0] and P.rad() < arb((1, -205)), "cutoff")
            results.append(dict(T=T, nodes=count, positive=positive, A=enclosure(P)))
        return dict(finite_only=True, length="161/100", values=results)
