"""Checks of conventions and finite formulas. Run python -m unittest -v."""
import cmath
import math
import unittest
from math import exp, pi, fsum
import check_limits as ym


class RectangleTests(unittest.TestCase):
    def test_flat_start_and_abelian_normalization(self):
        for n in (1, 2, 5):
            for m in (1, 4, 12):
                a, b = ym.rectangle(n, m, 0., 1.2)
                self.assertAlmostEqual(a, 1)
                self.assertAlmostEqual(b, 1)
        for s in (0.03, 0.5, math.inf):
            u = 1.2*ym.covariance(4, s)
            a, b = ym.rectangle(1, 4, s, 1.2)
            self.assertAlmostEqual(a, exp(-u/2))
            self.assertAlmostEqual(b, exp(-2*u))

    def test_green_kernel_bound(self):
        for h in (0.0, 0.4, 1.8):
            H = 1.8
            for s in (0.1, 2., math.inf):
                for m in (2, 10, 100):
                    v = ym.covariance(m, s, h, H)
                    tail = 2*H / (pi**2*(m-0.5))
                    self.assertTrue(0 <= v <= h + 1e-14)
                    self.assertLessEqual(h-v, h*exp(-s*pi**2/(2*H**2)) + tail + 1e-14)

    def test_single_strip(self):
        for n in (1, 2, 3, 10):
            z = 0.7*ym.covariance(1, 0.27)
            a, b = ym.rectangle(n, 1, 0.27, 0.7)
            self.assertAlmostEqual(a, ym.phi(n, z))
            self.assertAlmostEqual(b, ym.phi(n, 4*z))

    def test_n2_determinant_channel(self):
        # The exterior square of U(2) is its determinant. Tr G has variance 1.
        for z in (0., 0.01, 0.4, 2., 5.):
            p, q = ym.strip_moments(2, z)
            self.assertAlmostEqual(2*p-q, exp(-z/2))

    def test_rank_uniform_first_moment_bound(self):
        for n in (1, 2, 3, 8, 19):
            for m in (1, 4, 16, 64):
                for tau in (0.04, 1.0, 3.0, 9.):
                    t = tau*ym.covariance(m, 0.7)
                    a, _ = ym.rectangle(n, m, 0.7, tau)
                    self.assertLessEqual(abs(a-exp(-t/2)), t*t/(8*m)+2e-13)

    def test_double_winding_continuum(self):
        for n in (1, 2, 3, 9):
            for tau in (0.25, 1., 2.):
                _, value = ym.rectangle(n, 4096, math.inf, tau)
                _, target = ym.continuum(n, tau)
                self.assertLess(abs(value-target), 0.0002)


class TorusTests(unittest.TestCase):
    def test_periodic_charge_one_configuration(self):
        for m in (4, 8, 16):
            def east(j):
                return cmath.exp(-2j*pi*(j % m)/m**2)
            def north(i, j):
                return cmath.exp(2j*pi*(i % m)/m) if j == m-1 else 1
            phases = []
            for i in range(m):
                for j in range(m):
                    face = east(j)*north(i+1, j)/(east(j+1)*north(i, j))
                    phases.append(cmath.phase(face))
                    self.assertAlmostEqual(phases[-1], 2*pi/m**2)
            self.assertAlmostEqual(fsum(phases)/(2*pi), 1)

    def test_bridge_sign_and_orientation(self):
        tau = 8.
        signal = ym.bridge_signal(tau)
        self.assertAlmostEqual(signal.imag, exp(-3*tau/32))
        self.assertAlmostEqual(signal.real, 0.)
        self.assertAlmostEqual(ym.bridge_signal(tau, r=0.75), signal.conjugate())
        self.assertAlmostEqual(ym.bridge_signal(tau, charge=-1), signal.conjugate())

    def test_equilibrium_against_poisson_dual(self):
        # Poisson summation puts the unconditioned U(1) heat kernel in Fourier form.
        for tau in (1., 8., 20., 60.):
            def dual(r):
                return fsum(exp(-tau*(k-r)**2/2) for k in range(-40, 41))
            result = ym.charge_zero_equilibrium(tau)
            self.assertAlmostEqual(result, exp(-3*tau/32)*dual(0.25)/dual(0))
            self.assertLess(result, exp(-3*tau/32))


if __name__ == "__main__":
    unittest.main()
