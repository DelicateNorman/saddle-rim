"""Exact checks for the limiting cylinder and the smoothed edge trial."""

import sympy as S

r, y, p = S.symbols("r y p", positive=True)
c = S.Rational(1, 4)
lam = 1 - c
A = S.diag(S.Rational(13, 8), -S.Rational(9, 8))
B = S.diag(2, 0)
M = B - A
d = (M[0, 0] - M[1, 1]) / 2


def verify(baseline, boundary, cell):
    assert S.trace(M) == 2 * lam
    assert S.simplify(S.trace(M * M) / 8 + d * d / 4 - baseline) == 0
    assert (
        S.expand(
            (M[0, 0] * (1 - y * y) + M[1, 1] * y * y)
            + d * (1 - 2 * y * y)
            - boundary * y * y
        )
        == 0
    )
    q = p**2
    b = (q - c) / p

    # dp/dz=-b/(2p), f=height, J=int_z^infty f'^2
    def D(g):
        return S.diff(g, p) * (-b / (2 * p))

    f = 2 * p - 1
    J = 2 * (p - S.Rational(1, 2)) ** 2 / p
    assert S.simplify(D(f) + (q - c) / q) == 0
    assert S.simplify(D(J) + D(f) ** 2) == 0
    assert S.simplify(f - J / 2 - b) == 0
    moment = S.integrate(2 * p * b, (p, S.Rational(1, 2), 1))
    assert moment == cell and lam - J.subs(p, 1) / 2 == 3 * moment / 2
    # At kappa/k = r, cancellation of first variation in the cutoff error.
    assert S.expand(1 - 3 * r / 2 + r**3 / 2 - (1 - r) ** 2 * (1 + r / 2)) == 0
    return moment


args = [S.Rational(27, 128), 2 * lam, S.Rational(1, 3)]
print("baseline/pi", args[0], "cell", verify(*args), "edge/pi", 2 * args[2])
for i, name in enumerate(("omit exterior", "omit edge force", "double cell")):
    other = args.copy()
    other[i] = [S.trace(M * M) / 8, 0, 2 * args[2]][i]
    try:
        verify(*other)
    except AssertionError:
        print("rejected:", name)
    else:
        raise ArithmeticError(name)
