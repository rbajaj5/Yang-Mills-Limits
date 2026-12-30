# An upper bound on the U(N) Langevin spectral gap

[Overview](../README.md) · [Torus model](../TORUS.md) · [Numerical bounds](bounds.txt) · [Interval calculation](compact_bound.py) · [SU(2) experiment](README.md)

**Claim for review.** Fix total heat area $`\tau=8`$ and the [link generator](../TORUS.md#1-one-family-of-experiments) at its displayed speed. For any rank $`N\ge1`$ and even $`m\ge4`$, put $`M=m^2`$, the number of faces. The gap of minus the generator satisfies

```math
\gamma_{N,m}\le 12 M^{5/2}\exp(-\pi^2 M/16).
```

The estimate holds on the full space and on gauge-invariant functions. The proof uses a function of the determinant flux with positive variance and small Dirichlet energy. It also gives a lower bound on the integrated equilibrium autocovariance of a specific loop.

| Grid | Gap upper bound | Integrated autocovariance lower bound |
|---|---:|---:|
| 4 × 4 | 0.530 | 0.0218 |
| 6 × 6 | $`1.71\times10^{-5}`$ | 800 |
| 8 × 8 | $`2.27\times10^{-12}`$ | $`6.03\times10^9`$ |

The table uses the sharper expressions in section 4, rounded outwards. Section 5 treats rank growth separately. Both arguments concern stochastic relaxation. Neither makes a claim about the physical Hamiltonian mass gap. Every SU(N) determinant is one, so this test gives no information on the SU(2) trace experiment.

## 1. How much mass lies in odd flux sectors?

Write $`\mu`$ for equilibrium and $`\delta=8/M`$. With metric $`N\,\mathrm{Tr}(X^*Y)`$, write $`A=-\mathcal L`$ and let $`\mathcal E`$ be the associated Dirichlet form. The [lifted equilibrium law](../TORUS.md#3-lift-the-determinant-angles) supplies increments $`X_f`$ with $`\exp(iX_f)=\det P_f`$ and total $`2\pi k`$. Given $`k`$, their law is that of independent centered Gaussians of variance $`\delta`$ conditioned on this total. The weights of $`k`$ are proportional to

```math
t^{k^2} B_N(k),\qquad t=e^{-\pi^2/4}.
```

By the [character expansion](../UNIFORM.md#1-partition-bounds-and-the-mass-of-one-sector), $`B_N(k)`$ is positive and at most $`B_N(0)`$. In $`B_N(1)`$ the trivial term contributes one. Every other term contributes at least minus its weight in $`B_N(0)`$. The Casimir bound $`c'(\alpha)\ge H_\alpha/2`$ and the fact that at most two Dynkin labels have each given height weight imply, for $`u=e^{-2}`$,

```math
B_N(1)\ge2-B_N(0),\qquad
B_N(0)\le\prod_{j\ge1}(1-u^j)^{-2}
\le Z_* = \left(\frac{1-u}{1-2u}\right)^2.
```

The product inequality follows from $`\prod_j(1-u^j)\ge1-\sum_j u^j`$. Hence $`B_N(1)/B_N(0)\ge b=2/Z_*-1`$. Retain $`k=\pm1`$ in the odd numerator. Starting at $`k=2`$, the ratio between consecutive Gaussian weights is at most $`t^5`$. Therefore

```math
\Pr(k\ \mathrm{odd})\ge q=
\frac{2tb}{1+2t+2t^4/(1-t^5)}>0.06132.
```

## 2. A tail bound for one lifted face

Let $`f_v`$ be the centered Gaussian density of variance $`v`$. Given the total, the face density at $`x`$ is $`f_\delta(x) f_{8-\delta}(2\pi k-x)/f_8(2\pi k)`$. Mixing over $`k`$ cancels the Gaussian weight in this denominator. The resulting density relative to $`f_\delta(x)`$ is

```math
\sqrt{16\pi}\,
\frac{\sum_k B_N(k) f_{8-\delta}(2\pi k-x)}
     {\sum_k B_N(k)t^{k^2}}.
```

The denominator is at least $`B_N(0)`$. Bound each numerator coefficient by $`B_N(0)`$. The periodized Gaussian has Fourier coefficients $`e^{-j^2(8-\delta)/2}/(2\pi)`$. Since $`j^2\ge j`$ for positive integers, the density ratio is at most

```math
R=\sqrt{4/\pi}\left(1+\frac{2}{e^{(8-\delta)/2}-1}\right).
```

For U(1) alone, $`B_1(k)=1`$. One may take $`b=1`$ and drop the factor $`\sqrt{4/\pi}`$ in $`R`$ by keeping the full denominator. The periodized Gaussian at zero is at least its constant Fourier coefficient.

Set $`w=2\delta/\pi`$ and $`a=\pi-w`$. Integrating the Gaussian tail with the bound $`1\le x/a`$ for $`x\ge a`$ gives

```math
\Pr(|X_f|\ge a)\le p=R\frac{\sqrt{2\delta/\pi}}{a}\exp(-a^2/(2\delta)).
```

## 3. A test function with small energy

Let $`\phi`$ be odd and $`2\pi`$-periodic. On the positive half-circle it equals $`x`$ up to $`a`$ and decreases linearly from $`a`$ to zero on the remaining interval. For the oriented quarter-area square $`D`$ define

```math
g=\sin\left(\frac14\sum_f \phi(\mathrm{Arg}\,\det P_f)\right),
\qquad H=\mathrm{Im}\,\det\mathrm{Hol}(\partial D).
```

The angle is taken **after the determinant**. This differs from summing principal eigenangles in the original charge $`Q`$. No identification of $`Q`$ with $`k`$ is needed. The taper is Lipschitz, so $`g`$ belongs to the form domain. Complex conjugation centers both functions.

Except on an event of probability at most $`Mp`$, every lifted face has magnitude below $`a`$. There $`g=\sin(\pi k/2)`$. By determinant cancellation $`H`$ is the sine of the sum over the square. Given $`k`$, that sum has mean $`\pi k/2`$ and variance $`3\tau/16=3/2`$. Thus the ideal product has conditional mean $`e^{-3/4}\sin^2(\pi k/2)`$. The product error is at most two on the exceptional set. It follows that

```math
\mathrm{Var}_\mu(g)\ge q-Mp,\qquad
\langle H,g\rangle_\mu\ge q e^{-3/4}-2Mp.
```

Each link enters two faces with opposite signs. Its determinant angle differential on a tangent increment $`X`$ is $`\mathrm{Im}\,\mathrm{Tr}\,X`$, of dual norm one, attained at $`iI/N`$. The two contributions cancel if both adjacent angles are in the central arc. Otherwise the largest slope difference is $`1+a/w=\pi/w`$. The gradient norm at a link is therefore at most $`\pi/(4w)`$ almost everywhere, and it vanishes outside an event of probability at most $`2p`$. Summing over $`2M`$ links yields

```math
\mathcal E(g,g)\le 2M\cdot 2p\left(\frac{\pi}{4w}\right)^2
= E=\frac{M\pi^2p}{4w^2}.
```

## 4. Rayleigh quotient and integrated covariance

The fixed-grid diffusion is elliptic with smooth positive density on a connected compact manifold. On centered functions $`A`$ has a bounded inverse. Since $`g`$ is gauge invariant, it is admissible in either Rayleigh quotient. Apply Cauchy–Schwarz to $`A^{-1/2}H`$ and $`A^{1/2}g`$ and use the spectral theorem to obtain

```math
\gamma_{N,m}\le \frac{E}{q-Mp},\qquad
\int_0^\infty \langle H,e^{-sA}H\rangle_\mu\,ds
=\langle H,A^{-1}H\rangle_\mu
\ge\frac{(qe^{-3/4}-2Mp)^2}{E}.
```

The integral is **unnormalized**. For $`m=8`$, the one-face bound is about $`5.5733\times10^{-18}`$, the energy bound is about $`1.3898\times10^{-13}`$ and the overlap lower bound is about $`0.028968`$. [Evaluate all three grids](compact_bound.py) with 40-decimal interval arithmetic.

To check positivity and the bound at every finer mesh, expand the exponent.

```math
\frac{a^2}{2\delta}=\frac{\pi^2 M}{16}-2+\frac{16}{\pi^2 M}.
```

For $`M\ge16`$, the prefactor obeys $`4e^2 R/(\sqrt\pi\,a)\le 7`$ by evaluation at $`\delta=1/2`$, where $`R`$ is largest and $`a`$ smallest. Hence $`p\le7M^{-1/2}e^{-\pi^2 M/16}`$. The resulting upper bound on $`Mp`$ decreases from $`28e^{-\pi^2}`$, below 0.00145. Both lower bounds in section 3 are positive. Substituting $`E=\pi^4 M^3p/1024`$ gives the claimed constant 12.

## 5. Rank growth at fixed fine mesh

The explicit bound above is uniform in rank, so by itself it only detects refinement. The original [smoothed charge indicator](../TORUS.md#4-why-fixed-time-preserves-the-initial-condition-in-the-limit) gives a second estimate. Here $`\tau>0`$ may be any fixed heat area. Keep the fixed generator speed and take $`m`$ sufficiently large depending on $`\tau`$.

Write $`g_Q=\chi((2\pi)^{-1}\sum_f\mathrm{Tr}\,\theta(P_f))`$ as in that argument, and center it by subtracting its mean. Before centering it equals the indicator of $`k=1`$ when all lifted face paths are good. The [one-face path bound](../UNIFORM.md#3-excursions-of-unitary-brownian-motion) gives a failure probability at most $`C_\tau e^{-NM/(128\tau)}`$ per face. The probability of $`k=1`$ is bounded below uniformly in rank. By the [quarter-square bridge formula](../TORUS.md#5-evaluate-the-surviving-signal), the conditional mean of $`H`$ given $`k=1`$ is $`e^{-3\tau/32}`$. Consequently the overlap with $`H`$ stays bounded below by a positive constant depending only on $`\tau`$. Centering the test function leaves that overlap unchanged.

For a given link only the two incident faces matter. On their good arcs the two traced angle derivatives equal opposite determinant derivatives and cancel, even if another face elsewhere is bad. The derivative bound from the torus proof is uniform in rank. Summing the two-face union bounds over links gives

```math
\mathcal E(g_Q,g_Q)\le C_\tau M e^{-NM/(128\tau)}.
```

Since $`\Vert H\Vert_2\le1`$, the overlap also bounds the centered test function's norm from below. Both arguments in section 4 apply again, giving constants independent of rank and of the sufficiently fine mesh.

```math
\gamma_{N,m}\le C_\tau M e^{-NM/(128\tau)},\qquad
\int_0^\infty\langle H,e^{-sA}H\rangle_\mu\,ds
\ge c_\tau M^{-1}e^{NM/(128\tau)}.
```

This estimate uses the trace of the principal eigenangles and unspecified constants. The explicit numerical table uses only the determinant-angle argument in sections 1–4.
