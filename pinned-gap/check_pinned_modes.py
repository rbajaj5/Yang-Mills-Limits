#!/usr/bin/env python3
"""Cross-check the fully pinned harmonic problem. Requires Python 3 and NumPy.

Run python3 check_pinned_modes.py from pinned-gap/.
All inputs are deterministic. No interacting spectrum is evaluated.
The small pitches used for dense tests concern only the linear algebra.
"""
from math import asin, asinh, comb, cos, pi, sqrt, tan

import numpy as np


def root(f, low=0.9, high=1.0):
    """Bisection for the increasing secular equation below the first pole."""
    assert f(low) < 0 < f(high)
    for _ in range(55):
        mid = (low + high) / 2
        if f(mid) > 0:
            high = mid
        else:
            low = mid
    return (low + high) / 2


def row_law(N, m):
    """Transverse row weights of a linearized winding.

    The higher base-m offsets sum to a difference of uniform digits.
    The first reduction maps this displacement to a knot and adds a tent.
    Negative knot indices require floor division, including on unequal grids.
    """
    assert N >= 4 and N % 2 == 0 and m >= 2
    p = np.zeros(N)
    if N < 32 * m:
        p[0] = 1
        return p
    k = 1
    while 32 * k * m * m <= N:
        k *= m
    n = N // (32 * k)
    s = np.arange(1 - n, n)
    tent = (n - abs(s)) / n**2
    for i in range(1 - k, k):
        knot = (i * N) // (32 * k)
        p[(s + knot) % N] += tent * ((k - abs(i)) / k**2)
    assert abs(p.sum() - 1) < 2e-14 and p.min() >= 0
    assert p.max() <= (1 + 2e-14) / (n * k)
    return p


def frequency(p, delta=0.0):
    """Smallest frequency from a rank-one secular equation, with optional mesh."""
    N = len(p)
    w = 2 * N * np.sin(pi * np.arange(1, N // 2 + 1) / N)
    weights = abs(np.fft.rfft(p)[1:])**2
    weights[:-1] *= 2  # Nyquist is a single real mode.
    assert abs(1 + weights.sum() - N * np.sum(p**2)) < 1e-10 * N
    if delta:
        # Work with D and F^{-1} to avoid overflow for delta*w >> 1.
        z = delta * w
        d = (2 / delta) * w * np.tanh(z / 2)
        inverse_f = 2 * z * np.exp(-z) / (-np.expm1(-2 * z))
    else:
        d = w**2
        inverse_f = 1.0
    r = root(lambda u: u**2 * (1 + np.sum(weights / (d - u**2 * inverse_f))) - 1)
    return 2 * asinh(delta * r / 2) / delta if delta else r


def point(N):
    """Independent sine-product formula for an unblocked winding."""
    def equation(u):
        y = asin(u / (2 * N))
        return 2 * u * cos(y) * tan(N * y) - 1
    return root(equation)


def dense_2d(N):
    """One color on the actual square. Remove gradients by an SVD."""
    eye = np.eye(N)
    step = np.roll(eye, -1, axis=0) - eye
    dx, dy = np.kron(eye, step), np.kron(step, eye)
    gradient = np.vstack((dx, dy))
    curl = np.hstack((-dy, dx))
    B = np.zeros((2, 2 * N**2))
    B[0, :N] = 1
    B[1, N**2::N] = 1
    assert not np.any(B @ gradient) and not np.any(curl @ gradient)
    U = np.linalg.svd(gradient[:, 1:], full_matrices=True)[0][:, N**2-1:]
    restricted = np.vstack((N * curl, B)) @ U
    ev = np.linalg.eigvalsh(restricted.T @ restricted)
    assert len(ev) == N**2 + 1 and ev[2] >= 16 - 1e-9
    return np.sqrt(ev[:2])


def dense_axis(p):
    """One color and one winding in real axial coordinates."""
    N = len(p)
    step = np.roll(np.eye(N), -1, axis=0) - np.eye(N)
    mat = N**2 * (step.T @ step) + N * np.outer(p, p)
    return sqrt(np.linalg.eigvalsh(mat)[0])


def singlets(degree, copies):
    """Multiplicity of spin 0 in Sym^degree of 'copies' spin-1 triplets.

    Weight-0 minus weight-1 multiplicities cancel every nontrivial spin.
    """
    total = 0
    for up in range(degree + 1):
        for down in range(degree - up + 1):
            flat = degree - up - down
            ways = (comb(up + copies - 1, up) * comb(flat + copies - 1, flat)
                    * comb(down + copies - 1, down))
            total += ((up == down) - (up == down + 1)) * ways
    return total


def main():
    limiting = root(lambda u: 2 * u * tan(u / 2) - 1)
    print("Harmonic checks only. No physical finite-x energies are computed.")
    print(f"Point winding as N grows: 2 mu -> {2 * limiting:.12f}")
    for N in (4, 6, 8, 10):
        target = frequency(row_law(N, 64))
        assert abs(target - point(N)) < 1e-12
        assert np.max(abs(dense_2d(N) - target)) < 2e-10
    print("N = 4,6,8,10: both lowest spatial modes agree with the secular root (<2e-10).")
    for N in (64, 66, 128, 130, 262):
        p = row_law(N, 2)
        assert abs(dense_axis(p) - frequency(p)) < 1e-9
    print("m = 2: real-axis check passes at N = 64,66,128,130,262 (<1e-9).")
    nums = [singlets(i, 2) for i in range(3)]
    assert nums == [1, 0, 3]
    print(f"Two lowest color triplets: singlet multiplicities at degrees 0,1,2 = {nums}.")
    print("\n   m        N   geometry         2 mu             above boundary")
    for m in (64, 128):
        b = 32 * m
        ref = frequency(row_law(b - 2, m))
        assert ref > limiting
        assert all(point(n) > point(n + 2) for n in range(4, b - 2, 2))
        for N, name in [(b - 4, "point"), (b - 2, "last point"),
                        (b, "blocked"), (b + 2, "unequal"),
                        (b * m, "two levels"), (b * m + 18, "2-level mix")]:
            p = row_law(N, m)
            value = frequency(p)
            if N < b:
                assert abs(value - point(N)) < 1e-12
            if N != b - 2:
                assert value > ref + 1e-13
            print(f"{m:4} {N:8}   {name:12}  {2 * value:.12f}    {2*(value-ref):+.3e}")
    print("\nSampled frequency at m = 64, N = 131090")
    print("delta       mu_delta          (mu - mu_delta)/delta^2")
    p = row_law(131090, 64)
    mu = frequency(p)
    last = None
    for k in range(7, 13):
        delta = 2.0**(-k)
        measured = frequency(p, delta)
        difference = mu - measured
        assert 0 < difference < 10 * delta**2
        if last is not None:
            assert 3.0 < last / difference < 5.0
        last = difference
        print(f"2^-{k:<2}       {measured:.12f}    {difference / delta**2:.8f}")
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks.")
    main()
