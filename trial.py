"""Two-dimensional trial energy; the field is prescribed, not minimized."""

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander


def gauss(n, length):
    x, w = leggauss(n)
    P = legvander(x, n)
    # Integral of the interpolant from a node to the right endpoint
    A = np.empty((n, n))
    A[:, 0] = 1 - x
    A[:, 1:] = (P[:, : n - 1] - P[:, 2:]) / (2 * np.arange(1, n) + 1)
    inv = P[:, :n].T * (w / 2)
    inv *= (2 * np.arange(n) + 1)[:, None]
    return (1 + x[:, None]) * length / 2, w * length / 2, (length / 2) * (A @ inv)


def profile(z):
    h = 1.5 * z
    for _ in range(9):
        f = np.exp(-h)
        h -= (1 - f + 0.5 * (np.log((2 + f) / 3) + h) - z) / (f + 1 / (2 + f))
    f = np.exp(-h)
    assert np.max(abs(1 - f + 0.5 * np.log((2 + f) / (3 * f)) - z)) < 1e-12
    return f, -f * (2 + f) / (1 + f) ** 2


def energy(eps, n, N, factor=1.0):
    z, w, A = gauss(n, 24)
    a = np.arange(N) * 2 * np.pi / N
    sn, cs = np.sin(a), np.cos(a)
    kap = 2 * sn**2
    k = kap + factor * np.sqrt(eps)
    dk = 4 * sn * cs
    D = 1j * np.fft.fftfreq(N, 1 / N)

    def ang(g):
        return np.fft.ifft(D * np.fft.fft(g)).real

    def integral(g):
        return 2 * np.pi * np.mean(w @ (g * r * t))

    t = eps / k
    r = 1 - z * t
    assert np.min(r) > 0.5
    Hrr = 2 * cs**2
    Hrt = -2 * sn * cs
    f, df = profile(z)
    v = -eps * kap / k * f
    vr = kap * df
    vt = ang(v) - vr * z * t * dk / k
    # At fixed r, dtheta z = z k'/k and d_z v = -t v_r.
    vs = vt / r
    Ur = v * Hrr - 0.5 * vr**2
    U = t * (A @ Ur)
    Ut = ang(U) - Ur * z * t * dk / k
    G = 2 * v * Hrt - Ut / r - vr * vs
    L = r * t * (A @ (G / r))
    Lr = G + L / r
    Lt = ang(L) - Lr * z * t * dk / k
    hoop = (U + Lt) / r - v * kap + 0.5 * vs**2
    assert np.max(abs(Lr + Ut / r - L / r - 2 * v * Hrt + vr * vs)) < 1e-13
    vb = -eps * kap / k
    # Dirichlet integral of the exterior harmonic extension, with the 1/2 factor
    ext = np.pi * np.sum(np.abs(D) * np.abs(np.fft.fft(vb) / N) ** 2)
    boundary = 2 * np.pi * np.mean(0.75 * kap * vb)
    cost = integral(
        0.5 * (vr**2 + vs**2) - 1.5 * v - hoop + 0.5 * (np.maximum(hoop, 0) / eps) ** 2
    )
    shift = cost + ext + boundary
    ratio = -shift / eps
    rem = (shift + eps * 2 * np.pi / 3) / eps**1.75
    neg = integral(np.minimum(hoop, 0) ** 2 / (2 * eps**2))
    print(
        "%.2g" % eps,
        factor,
        n,
        N,
        "%.10f % .6f %.4g %.4g" % (ratio, rem, ext / eps**1.75, neg / eps**1.75),
    )


if __name__ == "__main__":
    for eps in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
        for n, N in [(56, 2048), (88, 8192), (88, 16384)]:
            energy(eps, n, N)
    for factor in (0.3, 0.5, 0.7, 0.85, 1.25, 1.75, 2.5):
        energy(1e-7, 80, 8192, factor)
