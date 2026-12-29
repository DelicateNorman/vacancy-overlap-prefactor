"""Independent numerical diagnostics for the displaced vacancy prefactor."""

import mpmath as mp
import numpy as np
from math import floor, cosh, pi, sin

mp.mp.dps = 65
Q = mp.mpf
wrong = []


def reject(f):
    if f:
        raise ValueError("bad control accepted")
    wrong.append(True)


def sine(n):
    return 0.5 if n == 0 else sin(pi * n / 2) / (pi * n)


def probe(d):
    idx = np.arange(-12, d + 13)

    def sign(x):
        return (-1) ** (int(x) // 2) * (1 if x % 2 == 0 or 0 < x < d else -1)

    def exact(x, y):
        return (
            sign(x) * sign(y) * (sine(abs(x) + abs(y)) - sine(abs(x - d) + abs(y - d)))
        )

    def proposed(x, y):
        if x == y:
            return 0.5 * ((x == 0) - (x == d))
        if (x - y) % 2 == 0:
            return 0
        if x % 2:
            return proposed(y, x)
        k = lambda b: 1 / (pi * (abs(x - b) + abs(y - b)))
        return k(0) + k(d) if 0 < y < d else (1 if y < 0 else -1) * (k(0) - k(d))

    M = np.array([[exact(int(i), int(j)) for i in idx] for j in idx])
    H = np.array([[proposed(int(i), int(j)) for i in idx] for j in idx])
    assert np.max(abs(M - H)) < 1e-14
    assert (
        abs(
            np.linalg.det(np.eye(len(idx)) - H) ** 2
            - np.linalg.det(np.eye(len(idx)) - H @ H)
        )
        < 1e-11
    )
    reject(abs(H[12, 13] - 1 / pi) < 1e-10)


def green(T, x, y, chi):
    # Direct sine series for the correction to identity.
    def term(j):
        return (
            mp.sin(mp.pi * j * x / T)
            * mp.sin(mp.pi * j * y / T)
            * chi
            / (mp.cosh(mp.pi**2 * j / T) - chi)
        )

    direct = 2 / T * sum(term(j) for j in range(1, 701))

    def rest(t):
        t = abs(t)
        if t == 0:
            return -1 / mp.pi**2
        if chi == 1:
            return -2 * t / (mp.pi**2 * mp.expm1(2 * t))
        return -t / (mp.pi**2 * mp.sinh(t))

    a = min(x, y)
    continuum = sum(
        rest(x - y + 2 * j * T) - rest(x + y + 2 * j * T) for j in range(-16, 17)
    )
    pole = 2 * (a - x * y / T) / mp.pi**2
    exact = continuum + pole * (chi == 1)
    assert abs(direct - exact) < Q("1e-51")
    if chi == 1:
        reject(abs(direct - continuum + pole) < Q("1e-7"))
    return abs(direct - exact)


def prefactor(T):
    val = mp.fprod(mp.tanh(mp.pi**2 * j / T) ** 4 for j in range(1, 1201))
    return val * mp.exp(T / 2) / T**2


for d in [2, 4, 12, 16, 22, 40, 54, 64, 96]:
    probe(d)
print("9 finite sections signs and paired determinants")
errs = [
    green(Q(T), Q(x), Q(T) - Q(y) if flip else Q(y), s)
    for T in (8, 16, 32)
    for x in ("0.5", "2.75")
    for y in ("1.75", "5.25", "7.5")
    for s in (1, -1)
    for flip in (True, False)
]
print("72 direct series versus image kernels", mp.nstr(max(errs), 5))
for T in (12, 24, 48, 96):
    z = prefactor(Q(T))
    print("T", T, "ratio to target", mp.nstr(z * mp.pi**2 / 4, 40))
    reject(abs(z - 2 / mp.pi**2) < mp.mpf("0.0001"))
assert abs(z - 4 / mp.pi**2) < mp.mpf("1e-37")

rng = np.random.default_rng(235)
n = 8
W = np.diag(np.linspace(0.1, 1, n))
A = rng.normal(size=(n, n)) * 0.01
A = A + A.T
D = np.diag([0.27, -0.27] * 4)
E = np.linalg.inv(W) @ (A - D) @ np.linalg.inv(W)
G = W @ np.linalg.inv(np.eye(n) - D) @ W
det = np.linalg.det
tr = np.trace
I = np.eye(n)
X = E @ G
reg = det(I - X) * np.exp(tr(X))
fact = reg * np.exp(-tr(A) - tr(E @ (G - W @ W)))
ratio = det(I - A) / det(I - D)
assert abs(ratio - fact) < 1e-12
reject(abs(ratio - fact * np.exp(tr(A))) < 1e-12)
print("finite regularized identity", ratio, fact, "total controls", len(wrong))
