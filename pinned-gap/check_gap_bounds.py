#!/usr/bin/env python3
"""Exact boundary and regression tests for the two heat-trace estimates."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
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


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks.")
    test_traces()
    test_compact()
    test_limit_bracket()
