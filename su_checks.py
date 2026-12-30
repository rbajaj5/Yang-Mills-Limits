"""Finite-rank torus character checks. Standard library, Python 3.10+.

Only the outer (complement) representation is truncated. Tensor products
inside the disk are complete. See SU.md for the formula and error bound.
"""
from functools import lru_cache
from math import exp, expm1, fsum, prod


def weights(n, cutoff):
    """SU(n) partitions with last row 0 and weighted Dynkin height <= cutoff."""
    if n < 2 or cutoff < 0:
        raise ValueError("Need n >= 2 and a nonnegative cutoff")

    def extend(rows, j, budget):
        if not j:
            yield rows
            return
        cost = min(j, n - j)
        for gap in range(budget // cost + 1):
            yield from extend((rows[0] + gap,) + rows, j - 1, budget - gap * cost)

    return extend((0,), n - 1, cutoff)


@lru_cache(maxsize=65536)
def casimir(rows):
    n = len(rows)
    value = sum(x * (x + n - 1 - 2*i) for i, x in enumerate(rows))
    return (n * value - sum(rows)**2) / n**2


def dual(rows):
    return tuple(rows[0] - x for x in reversed(rows))


@lru_cache(maxsize=32768)
def fundamental(rows):
    """Pairs (summand, dimension fraction) in rows tensor fundamental."""
    n = len(rows)
    terms = []
    for i in range(n):
        if i and rows[i] == rows[i-1]:
            continue
        out = list(rows)
        out[i] += 1
        # Weyl dimension ratio changes only for factors involving this row.
        factors = [rows[i] - rows[j] + j - i for j in range(n) if i != j]
        weight = prod(x + 1 for x in factors) / (n * prod(factors))
        terms.append((tuple(x - out[-1] for x in out), weight))
    return tuple(terms)


def real_trace_step(rows):
    """Multiply a normalized character by Re tr_n in the representation ring."""
    for child, p in fundamental(rows):
        yield child, p / 2
    for child, p in fundamental(dual(rows)):
        yield dual(child), p / 2


def trace_moments(n, tau=8.0, fraction=0.25, cutoff=14):
    """Return E[Re W] and E[(Re W)^2] from the truncated torus sum."""
    if tau <= 0 or not 0 < fraction < 1:
        raise ValueError("Positive area and a proper disk fraction required")
    a = tau * fraction

    @lru_cache(maxsize=32768)
    def once(rows):
        return fsum(w * exp(-a * casimir(x) / 2) for x, w in real_trace_step(rows))

    z, first, second = [], [], []
    for rows in weights(n, cutoff):
        c = casimir(rows)
        z.append(exp(-tau * c / 2))
        factor = exp(-(tau-a) * c / 2)
        first.append(factor * once(rows))
        second.append(factor * fsum(w * once(x) for x, w in real_trace_step(rows)))
    total = fsum(z)
    return fsum(first) / total, fsum(second) / total


def tail_bound(n, tau=8.0, fraction=0.25, cutoff=14):
    """Absolute truncation bound per raw moment, excluding roundoff."""
    b = tau * (1 - fraction)
    u = b / 16
    factor = prod(1 / -expm1(-u * min(j, n-j)) for j in range(1, n))
    return 2 * exp(-(b/4 - u) * (cutoff+1)) * factor


if __name__ == "__main__":
    print("SU(N) quarter square, tau=8, outer height <= 14")
    print("N   Gibbs mean     tilted start   raw moment tail bound")
    for rank in (2, 3, 4, 6, 8):
        mean, second = trace_moments(rank)
        tilt = mean + (second - mean**2) / 4
        print(f"{rank}   {mean:.8f}     {tilt:.8f}     {tail_bound(rank):.2e}")
    print(f"All six limits for the consistent tilt: {exp(-1):.8f}")
    print("Tail bounds exclude roundoff. No finite-time dynamics are simulated.")
