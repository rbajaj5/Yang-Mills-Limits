#!/usr/bin/env python3
"""Exact boundary and regression tests for the two heat-trace estimates."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial, log


def two_level(r):
    return (1 + r)**2 / (1 + r*r)


def test_traces():
    target = F(11, 10)**2 / (1 - F(3, 20))
    assert target == F(121, 85) == two_level(F(2, 9))
    assert F(11, 10)**3 / (1 - F(3, 100) - F(1, 40)) < target
    assert F(11, 10)**3 / (1 - F(2, 25)) > target
    # Work directly with rational Boltzmann factors. Degeneracies, including
    # another weight one, and the exact two-level saturators are intentional.
    tested = 0
    weights = [F(i, 9) for i in range(1, 10)]
    for count in range(1, 7):
        for tail in combinations_with_replacement(weights, count):
            r = tail[-1]
            q = 1 + sum(tail)
            q2 = 1 + sum(x*x for x in tail)
            ratio = q*q / q2
            assert q2 <= 1 + r*(q - 1)
            assert ratio >= two_level(r) >= 1 + r
            assert (ratio == two_level(r)) == (count == 1)
            assert ratio > target or r <= F(2, 9)
            tested += 1
    print(f"Two-time bound: {tested} spectra with rational weights passed.")
    print(f"At T=41: log(2)/41 = {log(2)/41:.10f}, log(9/2)/41 = {log(4.5)/41:.10f}.")


def test_compact():
    a = F(999, 1000)
    for c in [F(1, 144), F(500, 999), F(10**6)] + [F(i, 1000) for i in range(1, 1001)]:
        b = min(c, 1/(2*a))
        s = 2*b*a*a / (1+2*b*a)
        assert 0 < min(F(1, 100), F(36, 25)*c) < s <= a/2 < 1
    print("Compact separation: 1003 rational inputs including both breakpoints passed.")


def test_limit_bracket():
    # For 0 < q < 1, alternating series with consecutive truncations
    # enclose the sine and cosine. The sign of 2s sin(s/2) - cos(s/2)
    # determines the side of the unique limiting root on (0,1).
    def residual(s):
        q = s / 2
        def partial(offset, n):
            return sum((-1)**k * q**(2*k+offset) / factorial(2*k+offset)
                       for k in range(n+1))
        return (2*s * partial(1, 7) - partial(0, 8),
                2*s * partial(1, 8) - partial(0, 7))

    left, right = F("1.9203777478295"), F("1.9203777478296")
    assert residual(left/2)[1] < 0 < residual(right/2)[0]
    assert F(1, 4*(32*36-2)**2) < 1/(131072 * F(22, 7)**2)
    print("Rational sine and cosine bounds: 1.9203777478295 < 2 s_inf < 1.9203777478296.")


def test_cycle_moments():
    """Check the inverse moments without computing any trigonometric functions.

    g is the first column of the mean-zero inverse of the cycle Laplacian.
    The two moments are the traces of this circulant matrix and its square,
    after scaling the Laplacian by N^2. All operations here are exact.
    """
    counts = list(range(4, 130, 2)) + [2046, 2048, 2050]
    for n in counts:
        g = [F(n*n - 1 - 6*j*(n-j), 12*n) for j in range(n)]
        assert sum(g) == 0
        for j in range(n):
            assert 2*g[j] - g[j-1] - g[(j+1) % n] == int(j == 0) - F(1, n)
        u = F(1, n*n)
        m1 = g[0] / n
        m2 = sum(v*v for v in g) / n**3
        assert m1 == (1-u)/12
        assert m2 == (1+10*u-11*u*u)/720
        assert m1 + F(16, 15)*m2 <= F(229, 2700)
    print(f"Cycle inverse moments: {len(counts)} exact checks including 2046, 2048 and 2050.")


def test_matching():
    """Saturate the scalar bootstrap and exercise both signed loss extremes."""
    B = F(3, 4)
    eps = F(1, 37)
    loss = F(0)
    for j in range(80):
        assert loss <= 1
        loss += B / 4**j
        assert loss == 4*B/3 * (1 - F(1, 4**(j+1)))
    maximum = 4*B/3
    # A very large arbitrary common shift must cancel exactly.
    a, t = F(10**100, 7), F(10000001, 10)
    g1, g2 = F(7, 15), F(23, 25)
    errors = set()
    for e1, e2, d1, d2 in product([-eps, eps], [-eps, eps], [0, maximum], [0, maximum]):
        z1, z2 = a*t + g1 + e1 - d1, a*(2*t) + g2 + e2 - d2
        assert abs(z1 - a*t - g1) <= eps + maximum
        assert abs(z2 - a*2*t - g2) <= eps + maximum
        errors.add(2*z1 - z2 - (2*g1 - g2))
    assert min(errors) == -3*eps - 2*maximum and max(errors) == 3*eps + maximum
    print("Refinement: 80 saturating steps and all 16 signed error corners passed.")


def test_floor():
    # No floating-point evaluation of the physical defect tolerance.
    mu2 = 1 / (1 + F(229, 2700))
    margin = mu2 - F(9601, 10000)**2
    assert margin == F(7120271, 292900000000) > 0
    floor = 2*F(9601, 10000) - F(1, 10000) - F(84, 10**6)
    assert floor - F(48, 25) == F(1, 62500)
    print(f"Squared-frequency margin: {margin}. Final slack over 1.92: {floor-F(48,25)}.")
    print("These tests check the scalar argument, not interacting heat traces.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks.")
    test_traces()
    test_compact()
    test_limit_bracket()
    test_cycle_moments()
    test_matching()
    test_floor()
