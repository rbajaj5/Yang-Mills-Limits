"""Upper bound on the continuous-time compact U(N) Langevin gap, tau=8."""
import math

def bounds(m, ops=math, rank_one=False):
    if m < 4 or m % 2:
        raise ValueError('even m >= 4 required')
    pi, exp, sqrt = ops.pi, ops.exp, ops.sqrt
    one = exp(0)
    M = m*m
    delta = 8*one / M
    w = 2*delta / pi
    a = pi - w
    t = exp(-pi*pi/4)
    u = exp(-2)
    Zstar = ((1-u)/(1-2*u))**2
    ratio_lower = one if rank_one else 2/Zstar-1
    odd_lower = 2*t*ratio_lower / (1 + 2*t + 2*t**4/(1-t**5))
    tilt = 1 + 2/(exp((8-delta)/2) - 1)
    if not rank_one:
        tilt *= sqrt(4/pi)
    p = tilt * sqrt(2*delta/pi)/a * exp(-a*a/(2*delta))
    energy = M*pi*pi*p/(4*w*w)
    variance = odd_lower - M*p
    overlap = odd_lower*exp(-3*one/4)-2*M*p
    if not (variance>0 and overlap>0):
        raise ArithmeticError("No positive lower bound")
    return dict(odd_lower=odd_lower, face_tail_upper=p, energy_upper=energy,
                overlap_lower=overlap, gap_upper=energy/variance,
                integral_lower=overlap*overlap/energy)

def check_constants(iv):
    """Outward bounds for the uniform estimate in BOUND.md, sections 1–4."""
    pi, exp, sqrt = iv.pi, iv.exp, iv.sqrt
    half = iv.mpf("0.5")
    Rmax = sqrt(4/pi)*(1 + 2/(exp((8-half)/2)-1))
    K = 4*exp(2)*Rmax/(sqrt(pi)*(pi-1/pi))
    q = bounds(4,iv)['odd_lower']
    tail = 28 * exp(-pi*pi)
    assert K < 7 and tail < iv.mpf('0.00145') and q > iv.mpf('0.06132')
    assert q*exp(-iv.mpf('0.75')) > 2*tail
    assert 7*pi**4/(1024*(q-tail)) < 12
    for m, gap, area in [(4,'0.530','0.0218'), (6,'1.71e-5','800'), (8,'2.27e-12','6.03e9')]:
        d = bounds(m,iv)
        assert d['gap_upper'] < iv.mpf(gap)
        assert d['integral_lower'] > iv.mpf(area)


if __name__ == '__main__':
    from mpmath import iv
    if not __debug__:
        raise SystemExit("Use Python without -O for interval checks.")
    iv.dps = 40
    check_constants(iv)
    for rank_one in [False,True]:
        for m in (4,6,8):
            d = bounds(m,iv,rank_one)
            print('U(1)' if rank_one else 'uniform U(N)', m, d['gap_upper'],d['integral_lower'])
