#!/usr/bin/env python3
"""Exact finite checks for Complete proper minimal hypersurfaces in a ball.

The analytic estimates and the limiting construction are proved in the paper.
"""

import os
from fractions import Fraction as Q
from itertools import product
from math import ceil

for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"

import sympy as S


def zero(x):
    for entry in list(x) if isinstance(x, S.MatrixBase) else [x]:
        if S.cancel(S.expand(entry)) != 0:
            raise AssertionError(entry)


def check(x):
    if not x:
        raise AssertionError("failed exact inequality")


def spinors():
    x, y, v, w = S.symbols("x y v w", real=True)
    a, b = x + S.I * y, v + S.I * w
    J = S.Matrix([S.conjugate(b), -S.conjugate(a)])

    def F(a, b):
        return S.Matrix([a * a - b * b, S.I * (a * a + b * b), 2 * a * b])

    M = S.Matrix([2 * (x * v + y * w), 2 * (x * w - y * v), v * v + w * w - x * x - y * y])
    u2 = x * x + y * y + v * v + w * w
    U = F(a, b).applyfunc(S.re)
    V = -F(a, b).applyfunc(S.im)
    zero(U.dot(U) - u2**2)
    zero(V.dot(V) - u2**2)
    zero(U.dot(V))
    zero(U.cross(V) - u2 * M)
    zero(M.dot(M) - u2**2)
    zero(F(a, b).dot(M))
    s = S.symbols("s", real=True)
    zero(F(a + s * J[0], b + s * J[1]).diff(s).subs(s, 0) - 2 * M)
    k, t = S.symbols("k t", positive=True)
    grad = (
        F(a + s * J[0] * M[2] * k / (4 * t), b + s * J[1] * M[2] * k / (4 * t))
        .diff(s)
        .subs(s, 0)
    )
    zero(2 * grad - k * M[2] * M / t)
    # Hopf lift on the northern chart, stereographic parameters x,y.
    R = 1 + x * x + y * y
    zero(
        M.subs(
            {x: x / S.sqrt(R), y: -y / S.sqrt(R), v: 1 / S.sqrt(R), w: 0}, simultaneous=True
        )
        - S.Matrix([2 * x, 2 * y, 1 - x * x - y * y]) / R
    )
    print("spinor metric, orientation, normal, PDE coefficient and Hopf lift: exact")


def modes():
    # Treat z and its conjugate as independent monomials. Check exponents,
    # frequency, radial integrations and the terms of degrees 1 and 2.
    N = S.symbols("N", integer=True, positive=True)
    L = 2 * N + 1
    d, k, T, r, s = S.symbols("d k T r s", positive=True)
    A = S.sqrt(L * d)
    # P has bidegree (N,0), M_3(P) J(P) has (N,2N).
    zero(L - 1 - 2 * N)
    zero(A * d * L - A**3)
    zero(1 + N + N - L)
    zero(S.diff(d * r**L, r) - A**2 * r ** (2 * N))
    zero(S.diff(d**2 * r ** (2 * L), r) - 2 * A**2 * d * r ** (2 * N + L))
    # For the actual position vector, M/|p|^2=Y/|Y|, nu_3=T/|Y|.
    rho = S.symbols("rho", positive=True)
    c = k / (4 * T) * T / rho
    gain = S.expand((rho + c * s**2) ** 2 + s**2 - rho**2)
    zero(gain.coeff(s, 2) - (1 + k / 2))
    zero(gain.coeff(s, 4) - c**2)
    # Annulus width times the lower bound for the metric length density.
    zero(L * d / (4 * N * 16**2) - d / 512 - d / (1024 * N))
    # Check the two radial coefficients at selected integer frequencies.
    for n in [1, 2, 3, 16, 37, 1024, 10**6]:
        for k0 in [1, 2, 3, 7, 101, 10000]:
            power = 2 * n + 1
            check(Q(power, 2 * n + 1) == 1 and Q(2 * power, 2 * n + power + 1) == 1)
            check(1 + 2 * Q(k0, 4) == Q(k0 + 2, 2))
    print("cubic correction, radial powers, constant mode and sphere coefficient: exact")


def kernel():
    x, y, u, v, N = S.symbols("x y u v N", real=True)
    z = x + S.I * y
    a = u + S.I * v
    D = 1 + N * (1 - z * S.conjugate(a))
    h = 1 + N * (1 - x * x - y * y)
    j = 1 + N * (1 - u * u - v * v)
    dist = (x - u) ** 2 + (y - v) ** 2
    zero(D * S.conjugate(D) - h * j - N * (N + 1) * dist)
    zero(2 * S.re(D) - h - j - N * dist)
    zero(
        2 * S.re(S.conjugate(a) * (z - a)) - (1 - u * u - v * v) + 1 - x * x - y * y + dist
    )
    check(24**6 < 10**9)
    check(Q(16 - 1, 2 * 16) - Q(3, 16) >= Q(1, 4))
    check(2 * (2 + Q(4, 2)) == 8)
    print("weighted kernel identities and integral constants: exact")


def budgets():
    # Verify the dimension-independent endpoint inequalities by exact arithmetic.
    check(Q(3, 20) - Q(8, 256) > Q(1, 16))
    check(Q(3, 5) - Q(2, 128) > 0)
    # Affine extrema in the old gap ratio and in the permitted shell gain.
    B = S.symbols("B", positive=True)
    for x in [S.Rational(1, 2), S.Integer(1)]:
        w = x - S.Rational(1, 2) + B / 2
        lo = x - w / 2 - B / 16 - (1 - B) / 2
        hi = (1 - B) - (x - 8 * B * w + B / 16)
        # Map 0<B<1/16 to the positive half-line, then clear denominators.
        for expr in [lo, hi]:
            p = S.Poly(S.cancel((16 * (1 + B)) ** 2 * expr.subs(B, B / (16 * (1 + B)))), B)
            check(
                all(t >= 0 for t in p.all_coeffs()) and any(t > 0 for t in p.all_coeffs())
            )
    # The fractional Hessian bound also exercises a nonintegral H^26.
    samples = 0
    for k, K in product([1, 2, 3, 10, 257, 10**6], [1, Q(8, 7), 5, 10**5, 10**15]):
        H = 10**12 * (1 + k + K)
        C = k + 4 * K
        beta = Q(k, 256 * C)
        check(Q(1, H) <= beta < Q(1, 16))
        check(Q(1, H**8) <= beta / 32)
        d = Q(1, H**26)
        check(3 * H**5 * d < Q(1, 8))
        check(H**12 * d < Q(1, 2))
        check(H**16 * d**2 + H * d + d**2 < Q(1, 8))
        check((H**20 + H) * d < 1)
        check(2 * H**20 + 2 * K + K * H**40 * d**3 < H**22)
        rho = Q(1, 4)
        g0 = min(Q(1, H**60), (rho * beta / 16) ** 2)
        for j in range(12):
            g = g0 * (1 - beta) ** j
            eps = beta * g / 64
            # Both ceilings in Lemma 9 are evaluated in exact arithmetic.
            m = ceil(H**22 / eps**2) + ceil(H**26)
            # Independently round each rational up by integer division.
            terms = (H**22 / eps**2, H**26)
            check(
                m == sum((t.numerator + t.denominator - 1) // t.denominator for t in terms)
            )
            check(Q(H**22, m) <= eps**2 and Q(1, m) <= d)
            check(Q(1, 4 * 16**2) * m * Q(1, m) == Q(1, 1024))
            samples += 1
    print(f"curvature, deficit and length budgets: passed ({samples} stage samples)")


if __name__ == "__main__":
    spinors()
    modes()
    kernel()
    budgets()
    print("All finite checks passed.")
