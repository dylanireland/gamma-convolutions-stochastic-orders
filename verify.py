#!/usr/bin/env python3
"""Exact checks for the paper "Two questions of Kochar and Xu on weighted sums of gamma variables".

Only whole numbers and fractions are used. A number that is irrational (a value of the exponential function or a square
root) is enclosed between two fractions. No packages are needed. The last line is CONFIRMED, or the program stops with
an error. The file examples.json has to be in the same folder.
"""
import json
import os
from fractions import Fraction as F
from math import isqrt

BIG = 10 ** 60          # the sums below are rounded to multiples of 1/BIG, downwards or upwards


def need(ok, text):
    if not ok:
        raise SystemExit("ERROR: " + text)


def exp_minus(x):
    """Fractions below and above exp(-x), for a fraction x >= 0, from the series of exp(x)."""
    term = total = F(1)
    k = 0
    while k + 1 < 2 * x or term * 10 ** 60 > total:
        k += 1
        term = term * x / k
        total += term
    return 1 / (total + term), 1 / total      # every later term is at most half of the one before


def root(x):
    """Fractions below and above the square root of a fraction x >= 0."""
    n = isqrt(x.numerator * BIG * BIG // x.denominator)
    return F(n, BIG), F(n + 1, BIG)


# ---------------------------------------------------------------- Theorem 1.1, shape 1/2

def mixture(x, r, terms, up):
    """Rounded sums A of w_j T_j and B of w_j (T_0 + ... + T_j) over j <= terms, where w_j = r^j (1/2)(3/2)...(j-1/2)/j!
    and T_j is the sum of x^i/i! over i <= j. All terms are positive, so the rounding goes in one direction."""
    def div(a, b):
        return -(-a // b) if up else a // b
    w = power = t = u = a = b = BIG
    for j in range(1, terms + 1):
        w = div(w * r.numerator * (2 * j - 1), r.denominator * 2 * j)
        power = div(power * x.numerator, x.denominator * j)
        t += power
        u += t
        a += div(w * t, BIG)
        b += div(w * u, BIG)
    return F(a, BIG), F(b, BIG)


def tail_and_excess(small, large, q):
    """Enclosures of P(S > q) and of E (S - q)_+ for S = small X1 + large X2, where X1, X2 have shape 1/2.

    The Laplace transform shows that S/small is a gamma variable with the random shape 1 + J, where J = j has the
    probability sqrt(small/large) w_j with r = 1 - small/large. A gamma variable G with shape j + 1 has
    P(G > x) = exp(-x) T_j and E (G - x)_+ = exp(-x) (T_0 + ... + T_j)."""
    x, r = q / small, 1 - small / large
    n = int(110 / (1 - r))
    rest = r ** (n + 1) / (1 - r)                                    # w_j <= r^j and exp(-x) T_j <= 1
    rest2 = r ** (n + 1) * ((n + 2) / (1 - r) + r / (1 - r) ** 2)    # the same with the factor j + 1
    e, s = exp_minus(x), root(small / large)
    low, high = mixture(x, r, n, False), mixture(x, r, n, True)
    tail = s[0] * e[0] * low[0], s[1] * (e[1] * high[0] + rest)
    excess = small * s[0] * e[0] * low[1], small * s[1] * (e[1] * high[1] + rest2)
    return tail, excess


def spread_examples(rows):
    """If P(S > q) <= P(S' > q') and E (S' - q')_+ < E (S - q)_+, then W' < W at 1 - p = P(S > q), because the
    function W(p) of S' decreases in p."""
    for row in rows:
        s, t = [F(v) for v in row["first"]], [F(v) for v in row["second"]]
        need(max(t) >= max(s) and sum(t) >= sum(s) and sorted(s) == s and sorted(t) == t, "no weak submajorization")
        p1, w1 = tail_and_excess(s[0], s[1], F(row["q_first"]))
        p2, w2 = tail_and_excess(t[0], t[1], F(row["q_second"]))
        need(p2[0] >= p1[1], "tail probabilities in the wrong order")
        need(w2[1] < w1[0], "excess in the wrong order")
        print("  scales (%s, %s) and (%s, %s): 1-p = %.4g, W = %.8g > %.8g" %
              (s[0], s[1], t[0], t[1], float(p1[0]), float(w1[0]), float(w2[1])))


# ---------------------------------------------------------------- Lemma 2.1

def phi(a1, a2, kappa):
    """Enclosure of phi(kappa) = kappa (a1/b) M(a2, b+1, kappa) / M(a2, b, kappa), b = a1 + a2, M Kummer's series."""
    b = a1 + a2
    ends = []
    for c in (b + 1, b):
        both = []
        for up in (False, True):
            term = total = BIG
            n = 0
            while n + 2 < 2 * kappa or term > 1:
                f = (a2 + n) * kappa / ((c + n) * (n + 1))
                term = -(-term * f.numerator // f.denominator) if up else term * f.numerator // f.denominator
                total += term
                n += 1
                if n > 2000:
                    break
            both.append(total + (2 * term if up else 0))
        ends.append(both)
    front = kappa * a1 / b
    return front * F(ends[0][0], ends[1][1]), front * F(ends[0][1], ends[1][0])


def lemma():
    grid = [F(i, 4) for i in range(1, 161)]
    for a1, a2 in ((F(1, 4), F(1, 4)), (F(1, 2), F(1, 2)), (F(3, 4), F(3, 4)), (F(2), F(1, 2)), (F(1, 3), F(2, 3)),
                   (F(1, 2), F(1)), (F(1, 2), F(3, 2)), (F(2), F(2))):
        v = [phi(a1, a2, k) for k in grid]
        rising = [v[i][1] < v[i + 1][0] for i in range(len(v) - 1)]
        falling = [v[i][0] > v[i + 1][1] for i in range(len(v) - 1)]
        turn = rising.index(False) if False in rising else len(rising)
        if a2 >= 1:
            need(all(rising) and v[-1][1] < a1, "phi should rise and stay below a1")
            print("  shapes (%s, %s): phi rises on the whole grid up to 40 and stays below %s" % (a1, a2, a1))
        else:
            need(all(rising[:turn]) and all(falling[turn + 1:]) and turn + 3 < len(v), "phi should rise and then fall")
            need(all(low > a1 for low, _ in v[turn:]), "phi should stay above a1 after its largest value")
            print("  shapes (%s, %s): phi rises up to about %s, then falls, and stays above %s" % (a1, a2, grid[turn], a1))


# ---------------------------------------------------------------- Theorem 1.2

def value(tail, x):
    """Enclosure of the sum of (c + d x) exp(-x/h) over the entries (h, c, d) of tail."""
    low = high = F(0)
    for h, c, d in tail:
        e, f = exp_minus(x / h), c + d * x
        low += f * (e[0] if f > 0 else e[1])
        high += f * (e[1] if f > 0 else e[0])
    return low, high


def star_example():
    big = [(30, F(45, 29), F(0)), (10, F(-5, 9), F(0)), (1, F(1, 261), F(0))]
    flat = [(20, F(360, 361), F(1, 19)), (1, F(1, 361), F(0))]
    for tail, scales in ((big, (30, 10, 1)), (flat, (20, 20, 1))):
        for s in range(12):       # E exp(-sS) from the formula for P(S > x), against the product: 12 points prove the identity
            left = 1 - s * sum(c * F(h, 1 + s * h) + d * F(h, 1 + s * h) ** 2 for h, c, d in tail)
            right = F(1)
            for h in scales:
                right /= 1 + s * h
            need(left == right, "wrong formula for the distribution function")
    for x, sign in ((F(1), 1), (F(5), -1)):
        g, h = value(flat, x), value(big, F(9, 10) * x)               # upper tails at x and at 0.9 x
        need(g[1] < h[0] if sign > 0 else g[0] > h[1], "wrong sign")
        print("  shape 1: F_flat(%s) = %.6f, F_big(%s) = %.6f" % (x, 1 - float(g[0]), F(9, 10) * x, 1 - float(h[0])))


def all_n(limit):
    for n in range(3, limit + 1):
        big, flat = [30, 10] + [1] * (n - 2), [20, 20] + [1] * (n - 2)
        need(all(sum(big[:k]) >= sum(flat[:k]) for k in range(1, n)) and sum(big) == sum(flat), "no majorization")
        # (3/4)^(1/n) (n - 2 + 2/15) / (n - 2 + 1/10) < 1, as an inequality between whole numbers
        need(3 * (30 * (n - 2) + 4) ** n < 4 * (30 * (n - 2) + 3) ** n, "the inequality of Section 3 fails for n = %d" % n)
    print("  the inequality of Section 3 holds for n = 3, ..., %d" % limit)


def rates():
    """Example 3.4 of Kochar and Xu (2011): majorization of the rates."""
    def square_cv(rate):
        s = [1 / F(v) for v in rate]
        return sum(v * v for v in s) / sum(s) ** 2
    one, two = square_cv(("0.2", 1, 9)), square_cv(("0.2", 4, 6))
    need(one < two, "coefficients of variation in the wrong order")
    print("  rates (0.2,1,9) and (0.2,4,6): squared coefficients of variation %s and %s, divided by the shape" % (one, two))


if __name__ == "__main__":
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples.json")) as f:
        data = json.load(f)
    print("Theorem 1.1(b), shape 1/2")
    spread_examples(data["shape_one_half"])
    print("Lemma 2.1")
    lemma()
    print("Theorem 1.2")
    star_example()
    all_n(400)
    print("Remark on the rates")
    rates()
    print("CONFIRMED")
