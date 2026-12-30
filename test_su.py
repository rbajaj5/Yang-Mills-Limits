"""Independent checks of the SU(N) inputs. No continuum extrapolation."""
import cmath
from math import exp, fsum, pi, sin, cos
import unittest

from su_checks import casimir, dual, fundamental, weights, trace_moments, tail_bound


class SpecialUnitaryTests(unittest.TestCase):
    def test_casimirs(self):
        for n in range(2, 11):
            self.assertEqual(casimir((0,)*n), 0)
            self.assertAlmostEqual(casimir((1,) + (0,)*(n-1)), 1 - 1/n**2)
            self.assertEqual(casimir((2,) + (1,)*(n-2) + (0,)), 2)

    def test_tensor_decomposition(self):
        for n in range(2, 9):
            for rows in weights(n, 6):
                self.assertEqual(dual(dual(rows)), rows)
                self.assertAlmostEqual(casimir(dual(rows)), casimir(rows))
                children = fundamental(rows)
                self.assertAlmostEqual(fsum(w for _, w in children), 1)
                # The cross Casimir has trace zero in the tensor product.
                value = fsum(w * casimir(x) for x, w in children)
                self.assertAlmostEqual(value, casimir(rows) + 1 - 1/n**2)
                for x, w in children:
                    self.assertGreater(w, 0)
                    self.assertEqual(x[-1], 0)
                    self.assertEqual(x, tuple(sorted(x, reverse=True)))

    def test_su2_independent_class_integral(self):
        # Haar angle weight is (2/pi) sin(theta)^2. The sine denominators
        # of the two heat expansions cancel it. Use midpoint quadrature.
        for tau, r in ((8., 0.25), (5., 0.45), (10., 0.125)):
            count = 512
            sums = [[], [], []]
            for i in range(count):
                theta = pi*(i + 0.5)/count
                def series(t, power):
                    return fsum(k**power * sin(k*theta) * exp(-t*(k*k-1)/8)
                                for k in range(1, 43))
                kernel = series(tau*r, 1)*series(tau*(1-r), -1)
                for j in range(3):
                    sums[j].append(kernel*cos(theta)**j)
            w, w2 = trace_moments(2, tau, r)
            self.assertAlmostEqual(w, fsum(sums[1])/fsum(sums[0]), places=12)
            self.assertAlmostEqual(w2, fsum(sums[2])/fsum(sums[0]), places=12)

    def test_outer_tail(self):
        for n in (2, 3, 5, 7):
            lo = trace_moments(n, cutoff=9)
            hi = trace_moments(n, cutoff=13)
            for x, y in zip(lo, hi):
                self.assertLessEqual(abs(x-y), tail_bound(n, cutoff=9)
                                     + tail_bound(n, cutoff=13) + 1e-13)
            self.assertGreater(hi[1]-hi[0]**2, 0)
            self.assertGreater(hi[0], exp(-(1-1/n**2)))

    def test_charge_twist(self):
        # A traceless Lie algebra logarithm need not be the principal one.
        for n in (3, 5, 8):
            x = [2*pi/3, 2*pi/3, -4*pi/3] + [0.]*(n-3)
            twists = [[cmath.exp(1j*b*y) for y in x] for b in (1, -0.5, -0.5)]
            for row, expected in zip(twists, (1, 0, 0)):
                self.assertAlmostEqual(fsum(map(cmath.phase, row))/(2*pi), expected)
                self.assertGreaterEqual(min(abs(z+1) for z in row), 1-1e-14)
            for a, b, c in zip(*twists):
                self.assertAlmostEqual(a*b*c, 1)
            self.assertAlmostEqual(1.5*n*fsum(y*y for y in x), 4*pi*pi*n)

    def test_su2_no_charge_one(self):
        for k in range(1, 60):
            z = cmath.exp(1j*pi*k/60)
            self.assertAlmostEqual(cmath.phase(z) + cmath.phase(z.conjugate()), 0)


if __name__ == "__main__":
    unittest.main()
