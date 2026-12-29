"""Finite-difference check of the adjoint using the original radial equations."""

from math import exp, log, pi

import numpy as np
from scipy.integrate import quad, solve_ivp

opts = {"method": "DOP853", "rtol": 3e-12, "atol": 5e-14}


def physical(pc, r1, r2, drop):
    r0 = 1e-7

    def pressure_zero(r, y):
        return y[1]

    pressure_zero.terminal = True
    state = [4 * pi * (pc + 2) * r0 * r0 / 3, pc, 1.0]
    history = []
    for start, stop, c in [(r0, r1, 2.0), (r1, r2, 1.5 + drop), (r2, 2.0, 1.0)]:

        def rhs(r, x, c=c):
            u, p, Y = x
            v = 4 * pi * r * r * p
            w = v + 4 * pi * r * r * c
            D = 1 - 2 * u
            a = (u + v) / D
            K = (w + 3 * v) * (2 - a) / (u + v)
            return [
                (w - u) / r,
                -(2 * p + c) * a / r,
                (4 / D - Y**2 + (3 + 2 * u / D - K) * Y) / r,
            ]

        sol = solve_ivp(
            rhs,
            (start, stop),
            state,
            dense_output=True,
            events=pressure_zero,
            first_step=min(start / 8, 1.0e-4),
            **opts,
        )
        assert sol.success
        history.append((c, sol))
        state = sol.y[:, -1]
    C, pressure, Y = state
    assert abs(pressure) < 1e-9
    q = (
        C**5 / (1 - 2 * C) ** 3 / (4 * (1 - C) / (1 - 2 * C) - Y)
        - quad(lambda t: t**4 / (1 - 2 * t) ** 3, 0, C, epsabs=1e-14)[0]
    )
    return q, history


def transformed(state, r):
    u, p, Y = state
    d = (1 - 2 * u) ** 0.5
    A = (1 - u + 4 * pi * r * r * p) / d
    return np.array([d, A, d * (A - d) ** 2 * Y])


def field(x, t, c):
    d, A, U = x
    return np.array(
        [
            (1 - 4 * pi * exp(2 * t) * c) / d - A,
            4 * A - 2 * d - (A * A + 1) / d,
            (A * U + 4 * (A - d) ** 2 - U**2 / (A - d) ** 2) / d,
        ]
    )


def jacobian(fun, x):
    return np.array([np.imag(fun(x + 1.0e-25j * e)) / 1.0e-25 for e in np.eye(3)]).T


def adjoint(history):
    sol = history[-1][1]
    r = sol.t[-1]
    X = transformed(sol.y[:, -1], r)
    d, _A, _U = X
    u = (1 - d * d) / 2

    def endpoint(x):
        d, A, U = x
        v = A * d - (1 + d * d) / 2
        y = U / d / (A - d) ** 2
        C = (1 - d * d) / 2
        return np.array(
            [
                C**5 / d**6 / (4 + 4 * C / d**2 - y)
                - (C - u) * u**4 / (1 - 2 * u) ** 3,
                v,
            ]
        )

    dQ, dv = jacobian(endpoint, X)
    flow = field(X, log(r), 1.0)
    vec = dQ - (dQ @ flow) / (dv @ flow) * dv
    assert abs(vec[0]) < 1e-11
    val = [*vec, 0.0]
    for j in (2, 1):
        c, path = history[j]

        def rhs(t, lam, j=j, c=c, path=path):
            r = exp(t)
            x = transformed(path.sol(r), r)
            jac = jacobian(lambda w: field(w, t, c), x)
            return [*(-jac.T @ lam[:3]), (j == 1) * lam[0] * 4 * pi * r * r / x[0]]

        check = solve_ivp(rhs, (log(path.t[-1]), log(path.t[0])), val, **opts)
        assert check.success
        val = check.y[:, -1]
    return val[-1]


if __name__ == "__main__":
    for pc in [1.0, 4.0, 8.0, 12.0]:
        for r1, r2 in [(0.024, 0.064), (0.067, 0.105), (0.092, 0.135)]:
            base, history = physical(pc, r1, r2, 0.0)
            d = adjoint(history)
            eps = 0.0001
            vals = [physical(pc, r1, r2, k * eps)[0] for k in [-2, -1, 1, 2]]
            fd = (vals[0] - 8 * vals[1] + 8 * vals[2] - vals[3]) / (12 * eps)
            print(f"{pc:2.0f} {r1:.3f} {r2:.3f} adjoint={d:.9f} physical={fd:.9f}")
            assert abs(fd - d) < 1e-8 and abs(fd + d) > 1e-7
