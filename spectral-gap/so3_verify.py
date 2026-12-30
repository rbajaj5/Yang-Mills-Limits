"""Evaluate the SO(3) comparison with outward intervals. Requires mpmath 1.3.0."""
from mpmath import iv

def estimate(m):
    if not (m >= 4 and m % 2 == 0):
        raise ValueError('even m >= 4 required')
    M = m*m
    pi, exp = iv.pi, iv.exp
    delta = iv.mpf(8)/M
    w = delta/pi
    a = pi/2-w
    c = exp(-3)/(1-exp(-12))
    p = iv.sqrt(8*pi/delta)*exp(delta/8 - 2*a*a/delta)/(pi*(1-exp(delta-8)))
    variance = 1-M*p-(c+2*M*p)**2
    if not variance > 0:
        raise ValueError('The bound on the variance is inconclusive')
    gap = 2*M*p/(w*w*variance)
    return p, variance, gap

if __name__ == '__main__':
    iv.dps = 45
    for m, upper in [(4,'1.07'),(6,'8.05e-5'),(8,'1.92e-11')]:
        p,v,g = estimate(m)
        print(m, 'face probability upper', p, 'variance lower', v, 'gap upper',g)
        if not (g < iv.mpf(upper)):
            raise ArithmeticError('gap upper bound failed')
