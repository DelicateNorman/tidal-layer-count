"""Independent symbolic checks of the transformed vector field and adjoint."""

import sympy as s

d, A, U, a, Y, z, W, g = s.symbols("d A U a Y z W g")
F = 4 * A - 2 * d - (A**2 + 1) / d
G = (A * U + 4 * (A - d) ** 2 - U**2 / (A - d) ** 2) / d
f = (1 - g) / d - A


def zero(expr):
    if s.factor(expr) != 0:
        raise ArithmeticError(s.factor(expr))


def flow(phi):
    return phi.diff(d) * f + phi.diff(A) * F + phi.diff(U) * G


def coordinates():
    u = (1 - d**2) / 2
    v = d * A - (1 + d**2) / 2
    w = v + g
    h = (u + v) / d**2
    yy = U / d / (A - d) ** 2
    K = (w + 3 * v) * (2 - h) / (u + v)
    zero(flow(u) - w + u)
    zero(flow(v) - 2 * v + (w + v) * h)
    zero(flow(yy) - 4 / d**2 + yy**2 - (3 + 2 * u / d**2 - K) * yy)
    Z = 4 + 4 * u / d**2 - yy
    zero(flow(Z) - 4 * w / d**4 - K * yy + (5 + 6 * u / d**2) * Z - Z**2)
    zero(f.diff(d) - w / d**2 + h + u / d**2 + 1)
    zero(F.diff(d) - h**2 - 2 * h - 2 * u / d**2)
    # Vacuum directional derivative of the surface Q, using the integral endpoint.
    zero(
        (flow(u**5 / d**6 / Z) - u**4 / d**6 * flow(u)).subs(
            {g: 0, A: (1 + d**2) / (2 * d)}
        )
    )


def adjoint(linear=10):
    fd = F.diff(d)
    ratio = s.cancel(G.diff(d) / fd)
    j = s.cancel(fd**2 * (flow(ratio) + (F.diff(A) - G.diff(U)) * ratio - G.diff(A)))
    # Replace W after the differentiation, via g = w-v.
    v = d * A - (1 + d**2) / 2
    j = s.cancel(
        j.subs(g, W * d**2 - v).subs({A: d * (1 + a), U: d**3 * a**2 * Y}) / (2 * d * d)
    )
    num, den = j.as_numer_denom()
    for p in [num, den]:
        assert s.expand(p.subs(d, -d) - p) == 0
    j = s.cancel(num.subs(d * d, 1 / (1 + 2 * z)) / den.subs(d * d, 1 / (1 + 2 * z)))
    P = (10 * a**3 + 7 * a**2 + 16 * a * z - linear * (a + z)) * Y**2
    P += (2 * a**3 + 36 * a**2 * z + 16 * a**2 + 32 * (a + z) * (1 + 2 * z)) * Y
    P += (
        8 * a**2 * z
        + 4 * a**2
        + 32 * a * z * z
        + 32 * a * z
        + 8 * a
        + 16 * z * z
        + 8 * z
    )
    M = (
        (a * a + 10 * a + 6 * z) * Y**2
        + 2 * a * a * (1 + a) * Y
        + 4 * (a * a + 2 * a - 2 * z) * (1 + 2 * z)
    )
    zero(j + a * P - (W - 3 * z) * M)


def bounds():
    q = s.symbols("q")
    B = s.Rational(27, 20)
    eq = (
        4 * q * z * (1 + 2 * z)
        + q * (2 - a) * (4 + 4 * z - q / 2)
        - (5 + 6 * z) * q / 2
        + q * q / 4
        - q * (3 - q - a) / 2
    )
    zero(
        eq / q
        - (
            4
            + 9 * z
            + 8 * z * z
            - 7 * a / 2
            - 4 * a * z
            + (a / 2 - s.Rational(1, 4)) * q
        )
    )
    assert 4 - 5 * B / 4 - B**2 / 2 - s.Rational(3, 4) > 0
    t = s.symbols("t")
    assert s.cancel(t * (10 + 6 * t) / (1 + t)).subs(t, s.Rational(1, 4)) == s.Rational(
        23, 10
    )
    D = 4 * B * (4 + B) - (3 * B - 3) ** 2
    assert s.Rational(527, 100) ** 2 < D < s.Rational(528, 100) ** 2
    assert 2 / s.Rational(528, 100) * (
        s.Rational(157, 100) - (3 * B - 3) / s.Rational(527, 100)
    ) > s.Rational(1, 2)
    P = 4 + B + (3 - 3 / B) * t + t**2 / B
    I = sum(
        s.Rational(9, 4)
        / s.integrate(P, (t, s.Rational(3 * i, 2), s.Rational(3 * i + 3, 2)))
        for i in (0, 1)
    )
    assert I == s.Rational(212355, 577576)
    assert sum((2 * I) ** i / s.factorial(i) for i in range(4)) > 2
    print("Field, density and jump bounds, integral >=", I)


if __name__ == "__main__":
    coordinates()
    adjoint()
    print("State, vacuum and adjoint identities exact")
    bounds()
    try:
        adjoint(9)
    except ArithmeticError:
        print("Rejected an altered adjoint coefficient")
    else:
        raise AssertionError("wrong coefficient passed")
