"""Numerical stress tests for the vacancy-overlap prefactor, no error claims."""

import math

import numpy as np
from scipy.linalg import cholesky, eigh_tridiagonal


def grid(d, p, k, q):
    xs, ws = [], []

    def add(x, n):
        if n <= 0:
            return
        if n <= k:
            xs.extend(range(x, x + 2 * n, 2))
            ws.extend([1] * n)
            return
        # Jacobi coefficients for uniform discrete weights of spacing two.
        j = np.arange(1, k, dtype=float)
        u, v = eigh_tridiagonal(
            np.full(k, float(x + n - 1)),
            j * np.sqrt((float(n) ** 2 - j * j) / (4 * j * j - 1)),
        )
        xs.extend(u)
        ws.extend(n * v[0] ** 2)

    if p == 0:
        add(0, 1)
        add(d, 1)
    add(d // 2, int((d // 2) % 2 == p))
    for j, sgn, m in [
        (0, -1, d * 2**q),
        (d, 1, d * 2**q),
        (0, 1, d // 2 - 1),
        (d, -1, d // 2 - 1),
    ]:
        r = 1
        while r <= m:
            a = r + int(r % 2 != p)
            b = min(2 * r - 1, m)
            n = (b - a) // 2 + 1
            add(j + sgn * a if sgn == 1 else j - a - 2 * (n - 1), n)
            r *= 2
    return np.asarray(xs), np.sqrt(ws)


def estimate(d, k, q):
    x, w = grid(d, 0, k, q)
    y, v = grid(d, 1, k, q)

    def image(j):
        return np.sign(y - j) / (np.abs(x[:, None] - j) + np.abs(y - j))

    H = (w[:, None] * v / np.pi) * (image(0) - image(d))
    D = np.ones(len(x))
    D[0], D[1] = 0.5, 1.5
    U = cholesky(np.diag(D) - H @ H.T)
    return np.prod(np.diag(U)) ** 2 * math.sqrt(d)


if __name__ == "__main__":
    for d in [
        2,
        4,
        6,
        8,
        16,
        18,
        30,
        32,
        48,
        62,
        64,
        66,
        128,
        256,
        512,
        1024,
        2048,
        4096,
        16384,
        65536,
        262144,
        1048576,
    ]:
        z = estimate(d, 8, 20)
        b = estimate(d, 11, 24)
        print(
            d,
            "scaled",
            format(b, ".12g"),
            "delta",
            format(abs(z - b), ".5g"),
            "unscaled",
            format(b / math.sqrt(d), ".11g"),
        )
    for d in (2, 4, 8, 34, 64, 256, 1024, 16384, 262144, 1048576):
        a, b, c = estimate(d, 8, 32), estimate(d, 11, 32), estimate(d, 11, 30)
        print(
            d,
            "11 nodes radius 2^32 d",
            format(b, ".12g"),
            "order delta",
            format(abs(a - b), ".3g"),
            "cutoff delta",
            format(abs(b - c), ".3g"),
        )
    for d in range(2, 42, 2):
        X = np.arange(-d * 4, d * 5 + 1)

        def p(j, X=X):
            r = abs(X - j)
            return 0.5 * np.sinc(0.5 * (r[:, None] + r))

        E = np.linalg.det(np.eye(len(X)) - p(0) + p(d)) * np.sqrt(d)
        if abs(E - estimate(d, 10, 2)) > 1e-10:
            raise ArithmeticError
    print("20 direct boxes passed")
