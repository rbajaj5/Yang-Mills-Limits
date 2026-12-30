"""Frozen lifted U(1) Gaussian control. No compact-sector transitions."""
from math import exp, fsum, pi, sin
import numpy as np


def odd_probability(tau=8):
    # Fixed tau=8 in the experiment. First omitted weight is below 1e-85.
    weights = [exp(-2*pi*pi*k*k/tau) for k in range(-8, 9)]
    return fsum(weights[1::2]) / fsum(weights)


def rates(m, tau=8):
    return 4*m*m*sin(pi/m)**2/tau


def control(m, times, tau=8):
    """Analytic covariances, with t along the last axis."""
    times = np.asarray(times)
    area = np.zeros((m,m))
    area[:m//2, :m//2] = 1
    delta = tau/(m*m)
    coeff = (delta/(m*m)) * np.abs(np.fft.fft2(area))**2
    freq = 4*np.sin(pi*np.arange(m)/m)**2 / delta
    spec = np.add.outer(freq,freq)
    coeff[0, 0] = 0
    variance = 3*tau/16
    np.testing.assert_allclose(coeff.sum(), variance)
    np.testing.assert_allclose(np.sum(coeff*spec), 2*m)  # perimeter
    B = coeff.ravel() @ np.exp(-np.outer(spec.ravel(), times))
    even = exp(-variance) * np.sinh(B)
    odd = 2*exp(-variance) * np.sinh(B/2)**2
    p = odd_probability(tau)
    frozen = (1-p)*even + p*(odd+exp(-variance))
    return np.array([even, odd, frozen])


def strips(m, h=.125, count=25, nodes=32):
    x, w = np.polynomial.legendre.leggauss(nodes)
    grid = h*(np.arange(count)[:,None]+(x+1)/2)
    W = h/2 * (control(m,grid.ravel()).reshape(3,count,nodes) @ w)
    return W, -np.log(W[:,1:]/W[:,:-1]) / h


if __name__ == '__main__':
    p = odd_probability()
    print('P(k odd) =',p,'plateau =',p*exp(-1.5))
    for m in (4, 6, 8):
        h=.125
        w, a = strips(m,h)
        w2, a2 = strips(m,h,nodes=64)
        np.testing.assert_allclose(w,w2,rtol=2e-13)
        np.testing.assert_allclose(a,a2,atol=5e-14)
        assert np.all(np.diff(a,axis=1) < 2e-13)
        print('m =',m, 'asymptotic rates', rates(m),2*rates(m),0)
        print('C(0)',control(m,[0]).ravel())
        print('strip index, even, odd, frozen')
        for i in [0,1,2,4,8,16,23]:
            print(i, *(f'{v:.9g}' for v in a[:,i]))
