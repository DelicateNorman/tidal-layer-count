"""Exact replay of Sun's field comparison on a dyadic grid of boxes."""

import itertools
from fractions import Fraction as R
from math import comb

import sympy as s

b, x = s.symbols("b x")
ROWS = (
    (-5580, 2358, 466),
    (9304, -9773, -856),
    (-10751, 16333, 1004),
    (7682, -13899, -783),
    (-2571, 5172, 99),
)


def coefficients(poly):
    f = s.Poly(poly.subs(b, 21 * b / 25), b, x, domain=s.QQ)
    m, n = f.degree(b), f.degree(x)
    vals = [(i, j, R(p)) for (i, j), p in f.terms()]
    return [
        [
            sum(
                p * R(comb(k, i) * comb(l, j), comb(m, i) * comb(n, j))
                for i, j, p in vals
                if k >= i and l >= j
            )
            for l in range(n + 1)
        ]
        for k in range(m + 1)
    ]


def bisect(rows):
    left, right = [], []
    for row in rows:
        a, b1 = [], []
        while row:
            a.append(row[0])
            b1.append(row[-1])
            row = [(x + y) / 2 for x, y in itertools.pairwise(row)]
        left.append(a)
        right.append(b1[::-1])
    return left, right


def certify(box, depth=0):
    if min(map(min, box)) > 0:
        return 1
    if depth >= 18 or min(row[i] for row in (box[0], box[-1]) for i in (0, -1)) <= 0:
        raise ArithmeticError("nonpositive corner or subdivision limit")
    return sum(
        certify(child, depth + 1)
        for h in bisect(box)
        for child in bisect(list(zip(*h)))
    )


def replay(rows):
    H = 5 * b + sum(
        b**i * sum(t * x**j for j, t in enumerate(row)) / 500
        for i, row in enumerate(rows, 2)
    )
    Hb, Hx = H.diff(b), H.diff(x)
    cap = s.Rational(21, 25)
    A = Hx * (1 + 2 * x) * (H * x - b * (1 - x)) - H * (
        (1 + H) * (1 + 2 * x) + (1 - 2 * x - 2 * H) * (1 + b)
    )
    B = A + Hb * (H + (2 * H - 3) * b) * (1 + b)
    assert s.expand(B).coeff(b, 0) == s.expand(B).coeff(b, 1) == 0
    checks = [
        Hb,
        s.cancel(B / b**2),
        A.subs(b, cap),
        (H * (2 * H + 2 * x - 1) - Hx * (1 + 2 * x) * (1 - x)).subs(b, cap),
        s.Rational(27, 20) - H.subs(b, cap),
    ]
    return [certify(coefficients(p)) for p in checks]


if __name__ == "__main__":
    print("Positive Bernstein leaves", replay(ROWS))
    for first in [(100000, 0, 0), (-100000, 0, 0)]:
        try:
            replay((first, *ROWS[1:]))
        except ArithmeticError:
            continue
        raise AssertionError("altered field polynomial passed")
    print("Rejected two altered field polynomials")
