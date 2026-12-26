"""Independent physical radial and angular differences; no FFT derivative or spectral integration matrix."""

import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson
from scipy.fft import rfft


def physical(eps, n, N):
    # measured from the outside in; uniform radial spacing within each ray
    z = np.linspace(0, 20, n + 1)[:, None]
    f = (
        solve_ivp(
            lambda s, y: -y * (2 + y) / (1 + y) ** 2,
            (0, 20),
            [1.0],
            rtol=3e-13,
            atol=1e-20,
            dense_output=True,
            method="DOP853",
        )
        .sol(z[:, 0])
        .T
    )

    def slot(a, r=None):
        k = 2 * np.sin(a) ** 2
        t = eps / (k + eps**0.5)
        if r is None:
            r = 1 - z * t
        return t, r, k

    a = 2 * np.pi * np.arange(N) / N
    t, r, k = slot(a)
    ds = 20 / n

    def radial(g):
        return (-np.gradient(g, ds, axis=0, edge_order=2)) / t

    def angular(g):
        # neighbors on different radial grids. Interpolate the values at equal physical r.
        from scipy.ndimage import map_coordinates

        def nb(j):
            b = np.roll(np.arange(N), -j)
            dep = np.minimum(z * t / t[b], 20)
            return map_coordinates(
                g, [dep / ds, np.broadcast_to(b, r.shape)], order=3, mode="nearest"
            )

        return (nb(-2) - 8 * nb(-1) + 8 * nb(1) - nb(2)) / (12 * 2 * np.pi / N)

    def prim(g):
        return t * cumulative_simpson(g[::-1], dx=ds, axis=0, initial=0)[::-1]

    v = -t * k * f
    vr = radial(v)
    vs = angular(v) / r
    U = prim(2 * v * np.cos(a) ** 2 - vr**2 / 2)
    L = r * prim((-2 * v * np.sin(2 * a) - angular(U) / r - vr * vs) / r)
    e = (U + angular(L)) / r - k * v + vs**2 / 2
    delta = prim(
        r * (0.5 * (vr**2 + vs**2) - 1.5 * v - e + np.maximum(e, 0) ** 2 / (2 * eps**2))
    )[0]
    # real modes of the exterior correction
    g = rfft(v[0]) / N
    ext = (
        2 * np.pi * np.dot(abs(g) ** 2, np.arange(len(g)))
        - np.pi * (N // 2) * abs(g[-1]) ** 2
    )
    val = ext + 2 * np.pi * np.mean(0.75 * k * v[0] + delta)
    print(eps, n, N, "%.8f" % (-val / eps))


if __name__ == "__main__":
    for n, N in [(240, 512), (480, 1024), (960, 2048)]:
        physical(1.0e-4, n, N)
