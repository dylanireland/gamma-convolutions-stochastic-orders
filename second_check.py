#!/usr/bin/env python3
"""Second check for the paper "Two questions of Kochar and Xu on weighted sums of gamma variables".

Numerical integration with floating point numbers. It shares no code with verify.py and needs no packages.
The sum t X1 + X2 of independent gamma variables with shapes a1, a2 is R (1 - (1 - t) U), where R is a gamma variable
with shape a1 + a2 and U an independent beta variable with parameters a1, a2. The integrals over U are done with the
double exponential rule. The last line is CONFIRMED, or the program stops with an error.
"""
import math
import random


def need(ok, text):
    if not ok:
        raise SystemExit("ERROR: " + text)


def gamma_upper(b, x):
    """P(R > x) for a gamma variable R with shape b and scale 1."""
    if x <= 0:
        return 1.0
    front = math.exp(b * math.log(x) - x - math.lgamma(b))
    if x < b + 1:
        term = total = 1 / b
        n = 0
        while term > total * 1e-17:
            n += 1
            term *= x / (b + n)
            total += term
        return 1 - total * front
    c, d = 1e300, 1 / (x + 1 - b)
    value = d
    for i in range(1, 500):
        top, low = i * (b - i), x + 1 - b + 2 * i
        d = 1 / (top * d + low)
        c = low + top / c
        value *= c * d
        if abs(c * d - 1) < 1e-16:
            break
    return value * front


def beta_nodes(a1, a2, step=0.125):
    """Pairs (weight, u) for the mean of a function of a beta variable with parameters a1, a2."""
    out, scale = [], math.lgamma(a1 + a2) - math.lgamma(a1) - math.lgamma(a2)
    for j in range(-48, 49):
        y = math.pi * math.sinh(j * step)
        if abs(y) > 600:
            continue
        log_w = scale - a1 * math.log1p(math.exp(-y)) - a2 * math.log1p(math.exp(y))
        weight = step * math.pi * math.cosh(j * step) * math.exp(log_w)
        if weight > 1e-22:
            out.append((weight, 1 / (1 + math.exp(-y))))
    return out


class Sum:
    """theta_1 X_1 + theta_2 X_2 + ... as R V, R a gamma variable, V a mixture given by nodes."""

    def __init__(self, shape, nodes):
        self.b, self.nodes = shape, nodes
        self.mean = shape * sum(w * v for w, v in nodes)

    def parts(self, q):
        """P(S > q), E (S - q)_+ and the density at q."""
        tail = excess = density = 0.0
        for w, v in self.nodes:
            y = q / v
            if y > 700:
                continue
            up = gamma_upper(self.b, y)
            g = math.exp(self.b * math.log(y) - y - math.lgamma(self.b))   # y times the density of R at y
            tail += w * up
            excess += w * v * ((self.b - y) * up + g)
            density += w * g / q
        return tail, excess, density

    def quantile(self, upper, start=None):
        """The q with P(S > q) = upper: bisection to a rough value, then Newton steps in log q."""
        if start is None:
            low, high = 1e-12, self.mean + 1
            while self.parts(high)[0] > upper:
                high *= 2
            for _ in range(12):
                mid = math.sqrt(low * high)
                if self.parts(mid)[0] > upper:
                    low = mid
                else:
                    high = mid
            start = math.sqrt(low * high)
        z = math.log(start)
        for _ in range(60):
            q = math.exp(z)
            tail, _, density = self.parts(q)
            if upper < 0.5:
                move = (math.log(tail) - math.log(upper)) * tail / (density * q)
            else:
                move = (math.log(1 - upper) - math.log(1 - tail)) * (1 - tail) / (density * q)
            z += max(-1.0, min(1.0, move))
            if abs(move) < 1e-13:
                break
        return math.exp(z)

    def spread(self, upper):
        """The right spread function W(p) at p = 1 - upper."""
        return self.parts(self.quantile(upper))[1]


def two(a1, a2, t, scale=1.0):
    """scale (t X1 + X2), where X1, X2 have shapes a1, a2."""
    return Sum(a1 + a2, [(w, scale * (1 - (1 - t) * u)) for w, u in beta_nodes(a1, a2)])


def three(a, th):
    """th_1 X_1 + th_2 X_2 + th_3 X_3 with common shape a."""
    inner, outer = beta_nodes(a, a, 0.2), beta_nodes(2 * a, a, 0.2)
    nodes = [(w * z, u * (v * th[0] + (1 - v) * th[1]) + (1 - u) * th[2]) for w, u in outer for z, v in inner]
    return Sum(3 * a, [n for n in nodes if n[0] > 1e-18])


def phi(a1, a2, kappa):
    """kappa E U, where U has a density proportional to u^(a1-1) (1-u)^(a2-1) exp(-kappa u)."""
    nodes = beta_nodes(a1, a2, 0.0625)
    low = sum(w * math.exp(-kappa * u) for w, u in nodes)
    return kappa * sum(w * u * math.exp(-kappa * u) for w, u in nodes) / low


def table_spread():
    print("Table 1: W(p)/(1-p) for shape 1/2, scales (1,4) and (2,4)")
    y, x = two(0.5, 0.5, 0.25, 4), two(0.5, 0.5, 0.5, 4)
    signs = []
    for upper in (0.999999999, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.001, 0.0001):
        a, b = y.spread(upper), x.spread(upper)
        signs.append(b < a)
        print("  1-p = %-12g (1,4): %.4f   (2,4): %.4f   quotient %.5f" % (upper, a / upper, b / upper, a / b))
    need(signs == [False] * 4 + [True] * 5, "Table 1: unexpected order")


def table_factor():
    print("Table 2: K(s,t), the largest quotient W_s(p)/W_t(p), for the common shape a")
    for a in (0.25, 0.5, 0.75):
        row = []
        for s, t in ((0.25, 0.5), (0.25, 0.75), (0.5, 0.75)):
            low, high = two(a, a, s), two(a, a, t)
            def quotient(g):
                return low.spread(math.exp(-g)) / high.spread(math.exp(-g)), g
            best = max(quotient(0.5 + 0.5 * i) for i in range(36))
            best = max(quotient(best[1] + 0.05 * i) for i in range(-9, 10))
            need(best[0] > 1.001, "K(s,t) should be larger than 1")
            row.append("K(%g,%g) = %.3f" % (s, t, best[0]))
        print("  a = %-5g" % a, "  ".join(row))


def monotone_cases():
    count = 0
    for a1, a2, s, t in ((0.5, 1, 0.2, 0.7), (0.3, 1.5, 0.5, 0.9), (2, 1, 0.1, 0.6), (3, 2.5, 0.4, 0.8),
                         (0.5, 0.5, 0.3, 1), (0.25, 0.25, 0.8, 1), (0.75, 0.75, 0.1, 1), (0.9, 0.6, 0.5, 1), (2, 0.5, 0.6, 1)):
        low, high = two(a1, a2, s), two(a1, a2, t)
        for upper in (0.95, 0.7, 0.4, 0.2, 0.1, 0.03, 0.01, 1e-3, 1e-4, 1e-6):
            need(low.spread(upper) < high.spread(upper), "Theorem 1.1(a) fails for %r" % ((a1, a2, s, t, upper),))
            count += 1
    print("Theorem 1.1(a): %d comparisons" % count)


def derivative():
    """Lemma 2.2 against difference quotients, and its sign beyond the largest point of phi."""
    for a1, a2 in ((0.25, 0.25), (0.5, 0.5), (0.75, 0.75), (2, 0.5)):
        grid = [0.02 * i for i in range(1, 1500)]
        values = [phi(a1, a2, g) for g in grid]
        top = values.index(max(values))
        need(all(values[i] < values[i + 1] for i in range(top)), "phi should rise first")
        need(all(values[i] > values[i + 1] for i in range(top, len(values) - 1)), "phi should fall later")
        kap = grid[top]
        for t in (0.3, 0.6):
            k = 1 / t - 1
            for q in (0.5 * kap / k, 1.02 * kap / k):
                law = two(a1, a2, t)
                upper = law.parts(q)[0]
                h = 1e-4
                quotient = (two(a1, a2, t + h).spread(upper) - two(a1, a2, t - h).spread(upper)) / (2 * h)
                total, n, width = 0.0, 400, 40.0                      # Simpson rule on (q, q + 40)
                for i in range(n + 1):
                    x = q + width * i / n
                    c = 1 if i in (0, n) else 4 if i % 2 else 2
                    total += c * (phi(a1, a2, k * x) - phi(a1, a2, k * q)) * law.parts(x)[2]
                formula = total * width / n / 3 / (1 - t)
                need(abs(formula - quotient) < 2e-5 * (1 + abs(quotient)), "Lemma 2.2: %g against %g" % (formula, quotient))
                if q * k >= kap:
                    need(quotient < 0, "the derivative should be negative")
        print("Lemmas 2.1 and 2.2: shapes (%g, %g), phi is largest near %.2f" % (a1, a2, kap))


def weak_majorization():
    """Proposition 4.1: shapes a1 <= a2 with a2 >= 1."""
    rng = random.Random(1)
    for _ in range(12):
        a1, a2 = rng.uniform(0.1, 1), rng.uniform(1, 3)
        y = sorted((rng.uniform(0.2, 3), rng.uniform(0.2, 3)))
        x2 = y[1] * (1 + 0.3 * rng.random())
        x1 = min(x2, max(0.05, sum(y) - x2 + 0.3 * rng.random()))
        low, high = two(a1, a2, y[0] / y[1], y[1]), two(a1, a2, x1 / x2, x2)
        for upper in (0.9, 0.5, 0.1, 0.01, 1e-4):
            need(low.spread(upper) <= high.spread(upper) * (1 + 1e-9), "Proposition 4.1 fails")
    print("Proposition 4.1: 60 random comparisons")


def star():
    print("Table 3: quantiles of S for the scales (30,10,1) divided by those for (20,20,1), shape 1")
    big, flat = three(1, (30, 10, 1)), three(1, (20, 20, 1))
    limit = 0.75 ** (1 / 3)
    row = []
    for u in (1e-5, 1e-4, 1e-3, 0.01, 0.03, 0.1, 0.3, 0.5, 0.9, 0.99, 0.999):
        row.append(big.quantile(1 - u) / flat.quantile(1 - u))
        print("  u = %-7g quotient %.4f" % (u, row[-1]))
    need(limit > row[0] > row[1] > row[2] > row[3] > row[4], "Table 3: the quotient should fall first")
    need(all(row[i] < row[i + 1] for i in range(4, len(row) - 1)) and row[-1] > 1, "Table 3: the quotient should rise later")
    for a in (0.5, 2):
        big, flat = three(a, (30, 10, 1)), three(a, (20, 20, 1))
        low = min(big.quantile(1 - u) / flat.quantile(1 - u) for u in (1e-3, 0.01, 0.1, 0.2))
        need(low < limit - 0.005, "the quotient should fall below its limit at 0")
        print("  shape %g: limit at 0 is %.4f, smallest quotient seen %.4f" % (a, limit, low))


if __name__ == "__main__":
    table_spread()
    table_factor()
    monotone_cases()
    derivative()
    weak_majorization()
    star()
    print("CONFIRMED")
