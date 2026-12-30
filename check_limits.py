"""Reproduce the small numerical checks in the notes with Python 3.10+.

The deterministic part needs only the standard library. Use --sample to add
independent NumPy checks of GUE products and a lifted determinant bridge.
"""
import argparse
import math
from math import cos, exp, expm1, fsum, pi, sin, sqrt


def covariance(m, s, h=1.0, ceiling=1.0):
    """Diagonal v_m(s; h,h) of the mixed-boundary spectral projection."""
    if m < 1 or s < 0 or not 0 <= h <= ceiling or ceiling <= 0:
        raise ValueError("Invalid geometry, mesh or time")
    omega = ((k + 0.5) * pi / ceiling for k in range(m))
    return (2 / ceiling) * fsum(
        sin(w * h) ** 2 * -expm1(-2 * s * w**2) / w**2 for w in omega
    )


def laguerre(j, a, x):
    """Generalized Laguerre polynomial of degree j and parameter a."""
    prev, value = 0.0, 1.0
    for k in range(j):
        prev, value = value, ((2*k + 1 + a - x)*value - (k + a)*prev)/(k + 1)
    return value


def phi(n, z):
    x = z / n
    return exp(-x / 2) * laguerre(n - 1, 1, x) / n


def strip_moments(n, z):
    """Return p, q from AXIAL.md, section 4. Intended for moderate ranks and z.

    Write x=z/N. In the orthonormal probabilists' Hermite basis let B be the
    first N by N block for multiplication by exp(i sqrt(x) u) in N(0,1).
    The eigenvalue density of sqrt(N) GUE in our normalization is proportional
    to the squared Hermite determinant. Integrating all but one or two rows
    by orthogonality gives N²p = Nq + (Tr B)² - Tr(B²). For j<=k, with d=k-j,
    B_jk = exp(-x/2) (i sqrt(x))^d sqrt(j!/k!) L_j^d(x) = B_kj.
    This follows by integrating the product of two Hermite generating
    functions. The trace uses the square, not the absolute square.
    """
    x = z / n
    q = phi(n, 4*z)
    terms = []
    for j in range(n):
        weight = 1.0
        for d in range(n - j):
            if d:
                weight *= -x/(j+d)
            terms.append((2 if d else 1)*weight*laguerre(j, d, x)**2)
    tr_b_squared = exp(-x)*fsum(terms)
    p = phi(n, z)**2 + (n*q - tr_b_squared)/n**2
    return p, q


def rectangle(n, m, s, tau):
    """Boundary loop on a unit square, lambda=tau, winding once and twice."""
    if n < 1 or tau < 0:
        raise ValueError("Positive rank and nonnegative coupling required")
    z = tau * covariance(m, s) / m
    one = phi(n, z)**m
    if n == 1:
        return one, phi(1, 4*z)**m
    p, q = strip_moments(n, z)
    plus = p + (q-p)/(n+1)
    minus = p - (q-p)/(n-1)
    return one, ((n+1)*plus**m - (n-1)*minus**m) / 2


def continuum(n, tau):
    return exp(-tau/2), exp(-tau)*(math.cosh(tau/n)-n*math.sinh(tau/n))


def bridge_signal(tau, r=0.25, charge=1):
    """Conditional Wilson loop for the lifted Gaussian bridge, section 5."""
    angle = 2*pi*r*charge
    return exp(-tau*r*(1-r)/2) * complex(cos(angle), sin(angle))


def charge_zero_equilibrium(tau, cutoff=32):
    """Large-rank real equilibrium mean, truncated at |k|=cutoff."""
    weights = [(k, exp(-2*pi*pi*k*k/tau)) for k in range(-cutoff, cutoff+1)]
    return (fsum(w*bridge_signal(tau, charge=k).real for k, w in weights)
            / fsum(w for _, w in weights))


def sample():
    import numpy as np
    rng = np.random.default_rng(42017)
    count, n, m, s, tau = 12000, 3, 5, 0.25, 2.0
    z = tau*covariance(m, s)/m
    u = np.broadcast_to(np.eye(n), (count, n, n))
    for _ in range(m):
        shape = (count, n, n)
        x = rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
        g = (x + x.conj().transpose(0, 2, 1)) / (2*sqrt(n))
        eig, vec = np.linalg.eigh(g)
        v = (vec * np.exp(1j*sqrt(z)*eig)[:, None, :]) @ vec.conj().transpose(0, 2, 1)
        u = u @ v
    def report(name, values, target):
        est = values.mean()
        se = values.std(ddof=1)/sqrt(count)
        print(f"{name:18}  {est: .6f}    {target: .6f}    {se:.6f}")
        if abs(est - target) > 6*se:
            raise ArithmeticError(f"Check failed for {name}")
    print("\nIndependent sampling checks, 12000 draws, seed 42017")
    print("                     estimate     formula      std.error")
    for j, (mat, goal) in enumerate(zip((u, u@u), rectangle(n,m,s,tau)), start=1):
        report(f"winding {j}", mat.trace(axis1=1,axis2=2).real/n, goal)
    M, tau = 64, 8.0
    x = rng.normal(0, sqrt(tau/M), (count, M))
    x += (2*pi - x.sum(axis=1, keepdims=True))/M
    report("lifted k=1 bridge", np.sin(x[:, :M//4].sum(axis=1)), bridge_signal(tau).imag)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", action="store_true", help="run optional NumPy checks")
    args = parser.parse_args()
    tau = 2.0
    print("Unit square, tau=2, s=2. Finite spectral cutoffs")
    print("  N    m    winding 1    winding 2")
    for n in (1, 2, 8, 16):
        for m in (4, 16, 64):
            w1, w2 = rectangle(n, m, 2.0, tau)
            print(f"{n:3d} {m:4d}   {w1: .7f}   {w2: .7f}")
        c1, c2 = continuum(n, tau)
        print(f"{n:3d}  eq.   {c1: .7f}   {c2: .7f}   continuum at equilibrium")
    print(f"joint      {exp(-tau/2): .7f}   {(1-tau)*exp(-tau): .7f}")
    print("\nQuarter-area determinant loop, tau=8. Analytic predictions")
    print("                      time first   mesh or rank first")
    for k, name, equilibrium in [(1, "Q=1 imaginary", 0.0),
                                 (0, "Q=0 real", charge_zero_equilibrium(8.0))]:
        value = bridge_signal(8.0, charge=k)
        print(f"{name:20}  {equilibrium:.8f}   {value.imag if k else value.real:.8f}")
    if args.sample:
        sample()


if __name__ == "__main__":
    main()
