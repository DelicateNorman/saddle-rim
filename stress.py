"""Sample a cofactor stress, including transition and edge. This is not a certificate."""

import numpy as np
from trial import profile


def stress(eps, eta, angles, depth):
    # Differentiate phi= -eps G(z) chi(h)/k in coordinates s,k.
    # z=s k/eps, h=12s/k. Use both first and second partials.
    a = angles[None, :]
    k = 2 * np.sin(a) ** 2 + eta
    kp = 2 * np.sin(2 * a)
    kpp = 4 * np.cos(2 * a)
    s = depth(k)
    r = 1 - s
    z = s * k / eps
    f, _ = profile(np.minimum(z, 100.0))
    p = 0.5 * (1 + f)
    g = f * (2 + f) / 4
    G = (2 / 3) * (1 - p**3)
    Gp = g
    Gpp = -g / p
    h = 12 * s / k
    u = np.clip(2 * h - 1, 0, 1)
    chi = 1 - u**3 * (10 - 15 * u + 6 * u**2)
    cp = -60 * u**2 * (1 - u) ** 2
    cpp = -240 * u * (1 - u) * (1 - 2 * u)
    # first derivatives use Euler operators s d_s and k d_k
    Z = z * Gp
    Q = Z + z * z * Gpp
    H = h * cp
    J = H + h * h * cpp
    b = -eps / k
    A = b * (Z * chi + G * H)
    B = b * ((Z - G) * chi - G * H)
    AA = b * (Q * chi + 2 * Z * H + G * J)
    AB = b * ((Q - Z) * chi - G * (H + J))
    BB = b * ((Q - 2 * Z + G) * chi - 2 * (Z - G) * H + G * J)
    rr = (AA - A) / s**2
    ra = -AB * kp / (s * k)
    tt = (BB - B) * (kp / k) ** 2 + B * kpp / k
    Trr = 0.25 - A / (r * s) + tt / r**2
    Trt = -ra / r + B * kp / (k * r**2)
    Ttt = 0.25 + rr
    assert np.min(Ttt) > 0
    return (Trr - Trt**2 / Ttt).min(), Ttt.min()


def sample(eps, factor=32):
    eta = factor * eps ** (1 / 3)
    a = np.linspace(0, np.pi / 2, 301)
    vals = [
        stress(eps, eta, a, s)
        for s in [
            lambda k: np.geomspace(0.0001, 20, 220)[:, None] * eps / k,
            lambda k: np.linspace(0.48, 1.02, 181)[:, None] * k / 12,
        ]
    ]
    minima = np.min(vals, axis=0)
    print(eps, "Schur and hoop minima", minima)
    assert min(minima) > 0.125


if __name__ == "__main__":
    try:
        sample(1.0e-7, 16)
    except AssertionError:
        print("rejected: narrow stress cutoff")
    else:
        raise ArithmeticError("cutoff")
    for e in [1e-5, 1e-7, 1e-9, 1e-11]:
        sample(e)
