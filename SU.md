# SU(N) torus · Do all six orders agree?

[Overview](README.md) · [Research ledger](LEDGER.md) · [Dynamics at fixed rank](SU-DYNAMICS.md) · [Rare charge-one start](SU-DEFECT.md) · [Checks](su_checks.py)

**Yes for the zero-charge Gibbs start and for consistent bounded changes of the Gibbs density.** The normalized fundamental loop around a square of one quarter of the total area has limiting expectation $e^{-\tau/8}$ in each order. At $\tau=8$ this is $0.36787944$. The same question for every initial law has no unconditional affirmative answer. A finite-rank continuum limit requires some compatibility of the preparations across meshes.

## What is held fixed

Use the unit flat torus and the local link Langevin dynamics of [TORUS.md](TORUS.md), now with $G=SU(N)$, $N\ge2$. With $m$ even, $M=m^2$, $\delta=\tau/M$ and $\tau>0$, set

```math
d\pi_{N,m}=\rho\,dU,\quad
\rho=Z_N(\tau)^{-1}\prod_f p_\delta(P_f),\quad
\mathcal L=\rho^{-1}\sum_e\mathrm{div}_e(\rho\nabla_e),\quad P_s=e^{s\mathcal L}.
```

Use probability Haar measure, metric $`N\,\mathrm{Tr}(X^*Y)`$, and heat generator $\Delta/2$. The link diffusion has the displayed fixed speed. Put $`W_\ell(U)=N^{-1}\mathrm{Tr}\,\mathrm{Hol}_\ell(U)`$ in the defining representation. The quantity tested is $F_{N,m}(s)=\nu_{N,m}(P_s W_\ell)$ for the specified initial law $\nu_{N,m}$. All limits below are for expectations. Take a fixed geometric loop carried by a coarse grid, with each edge subdivided on compatible refinements.

**Reading the table.** R means rank $N\to\infty$, M means mesh refinement $m\to\infty$, and S means equilibrium $s\to\infty$. Read from left to right. A check means the common value $e^{-\tau/8}$ is proved here for the quarter-square. A dash marks an order left unresolved here.

| Initial law | SMR | SRM | MSR | MRS | RSM | RMS |
|---|---|---|---|---|---|---|
| Gibbs conditioned on $Q=0$ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Consistent bounded tilt, dyadic grids | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| All links identity, dyadic grids | ✓ | ✓ | ✓ | — | — | — |
| Literal lattice $Q=1$, $N\ge3$ | ✓ | ✓ | — | — | ✓ | ✓ |

Here $`Q=\sum_f\mathrm{Tr}\,\mathrm{Arg}(P_f)/(2\pi)`$ uses principal **eigenangles**. On $SU(N)$ each summand is already an integer. It need not vanish on a coarse grid, even though every determinant is one. Charge zero conditioning and the zero connection are different initial states. The former conditions a random Gibbs field. The latter fixes every link. The old determinant observable is identically one on this group, with identically zero imaginary part.

## 1. The equilibrium input

Heat kernels convolve exactly under face merging, so expectations of fixed coarse loops in equilibrium are independent of the subdivision. For a simple disk loop of heat area $`0<a<\tau`$, integration over the complementary punctured torus gives the holonomy density for class functions

```math
p_a(u)w(u),\qquad
w(u)=\frac{\int p_{\tau-a}(u^{-1}[A,B])\,dA\,dB}{Z_N(\tau)}.
```

This is the same central convolution as in [the torus proof](TORUS.md#3-lift-the-determinant-angles). The character ratio bound and the special-unitary part of [the partition estimate](UNIFORM.md) give

```math
0\le w(u)\le Z_N(\tau-a)/Z_N(\tau)\le
C_{\tau-a},\qquad C_b=\prod_{j\ge1}(1-e^{-bj/4})^{-2}.
```

Under the disk law $p_a$, the fundamental Casimir is $c_F=1-N^{-2}$ and the adjoint Casimir is $2$ in this metric. The decomposition of the fundamental times its conjugate into the scalar and adjoint representations gives, with $W=\mathrm{Tr}(u)/N$,

```math
\mathbb E_{p_a}W=e^{-ac_F/2},\qquad
\mathbb E_{p_a}|W|^2=N^{-2}+(1-N^{-2})e^{-a}.
```

Consequently

```math
\mathbb E_\pi |W-e^{-a/2}|^2
\le C_{\tau-a}\left[\frac{1-e^{-a}}{N^2}
-2e^{-a}(e^{a/(2N^2)}-1)\right]
\le C_{\tau-a}\frac{1-e^{-a}}{N^2}.
```

For $a=\tau/4$ the target is $e^{-\tau/8}$. At finite rank the punctured-torus factor matters. Generally the disk mean alone is not the torus expectation.

**Other loops.** [Dahlqvist–Lemoine, Theorem 1.2](https://arxiv.org/pdf/2201.05886#page=7) proves equilibrium convergence in probability for all fixed torus Wilson loops, including $SU(N)$. Match the heat semigroup when converting area conventions. The limit $\Phi(\ell)$ is zero for noncontractible loops and the planar master field of a closed lift otherwise. Boundedness upgrades this to $L^2$. We use this general theorem only for the extension beyond simple disk loops.

## 2. Why the charge-zero start commutes

Attach the auxiliary short Brownian paths of [UNIFORM.md](UNIFORM.md) to the faces, now in $SU(N)$. The one-face domination uses $Z_N$ for $SU(N)$. The Brownian drift coefficient in magnitude is $c_F/2\le1/2$ and removal of the scalar noise direction only decreases the scalar martingale bracket. Thus the same net estimate holds. If every path stays within operator distance one of the identity, its continuous sum of principal eigenangles stays zero, since the determinant remains one. Hence for all sufficiently fine meshes,

```math
\pi(Q\ne0)\le C_\tau' M e^{-NM/(128\tau)}.
```

Write $\nu=\pi(\cdot\mid Q=0)$. For any bounded $|W|\le1$, splitting $\pi$ by the conditioning event and using invariance gives

```math
\sup_{s\ge0}|\nu P_s W-\pi W|\le2\pi(Q\ne0).
```

Exactly the same reasoning works if we require each face charge to be zero. Only the initial state is conditioned. Subsequent dynamics run without restriction.

* S first gives the equilibrium law at every fixed $N,m$ by connectedness, strict positivity and ellipticity as in [TORUS.md](TORUS.md#2-equilibrate-before-refining).
* M first gives the same finite-rank equilibrium expectation at every fixed time by the uniform estimate and exact subdivision consistency.
* R first gives $\Phi(\ell)$ at every fixed time for each sufficiently fine grid, by the estimate and section 1. An inner limit on this tail suffices.

In each case the remaining two limits commute. This also gives joint convergence as rank and mesh grow for arbitrary stochastic times. No fixed-rank dynamical scaling theorem is needed in this case.

## 3. A nonstationary family that changes the measured loop

Take dyadic $m=2^j$ and an initial law $`d\nu=f_N\,d\pi`$ where $f_N$ is a nonnegative mean-one bounded continuous function of finitely many **fixed** dyadic loop holonomies, invariant under gauge transformations. Use the same function on each refinement and assume $`\sup_N\Vert f_N\Vert_{L^2(\pi)}<\infty`$. One example for the observed loop is

```math
f_N=1+\tfrac14(\mathrm{Re}\,W_\ell-\pi\,\mathrm{Re}\,W_\ell).
```

It lies between $1/2$ and $3/2$ and shifts the initial real expectation by $`\mathrm{Var}_\pi(\mathrm{Re}\,W_\ell)/4`$, strictly positive for a simple disk loop at finite rank.

By invariance and Jensen's inequality $P_s$ contracts $L^2(\pi)$. Therefore

```math
\sup_{m,s}|\nu P_s W_\ell-\Phi(\ell)|
\le\Vert f_N\Vert_2\,\Vert W_\ell-\Phi(\ell)\Vert_2\longrightarrow0 .
```

Both norms on the right use the fixed coarse graph. This proves any joint limit with rank growing and both R-first orders. The S-first orders use finite-lattice ergodicity. For M first, the [fixed-rank argument](SU-DYNAMICS.md) proves existence at every fixed time and convergence of that continuum expectation to equilibrium at long times. This proves MSR. Passing the uniform estimate through the mesh limit proves MRS. These arguments work for every fixed dyadic rectilinear loop.

**Why compatibility matters.** If instead the sign of the $1/4$ in the simple disk example alternates with $j$, then at fixed $N$ the two mesh subsequences have different expectations at every finite time. The difference tends to half the continuum autocovariance of the centered real loop. This is strictly positive by its nonzero variance and the spectral formula $`\int e^{-su}\,d\sigma(u)>0`$ for a nonzero positive spectral measure. Thus even uniformly bounded densities alone do not guarantee that the inner mesh limit exists.

## 4. An entropy bound for a disk loop

For any initial law absolutely continuous with respect to $\pi$ with relative entropy $D(\nu\Vert\pi)$, one has

```math
\boxed{\displaystyle
\sup_{s\ge0}|\nu P_s W-e^{-ac_F/2}|
\le\frac{\sqrt{2a\,[D(\nu\Vert\pi)+\log C_{\tau-a}]}}{N}.}
```

Indeed under $p_a$ the centered trace is a stochastic integral of $`e^{-c_F(a-r)/2}\mathrm{tr}_N(U_r\,dB_r)`$ over $0\le r\le a$. For a real projection in any complex direction its bracket is at most $a/N^2$. To see this, sum the squared trace coefficients over the orthonormal traceless basis. Including the scalar direction gives exactly $1/N^2$ by Hilbert–Schmidt completeness. The exponential martingale bound on the disk thus gives a moment generating function at most $\exp(t^2 a/(2N^2))$. The density domination in section 1 costs a factor $C_{\tau-a}$. Apply the entropy variational inequality to the state at time $s$, use $D(\nu P_s\Vert\pi)\le D(\nu\Vert\pi)$, choose the projection along the mean difference, and optimize in $t>0$.

Thus consistent bounded continuous tilts at each rank with entropy $o(N^2)$ also yield all six orders for this disk loop, even without a uniform $L^2$ bound. For the conditional law of an event $E$ the entropy is $-\log\pi(E)$. [The charge-one calculation](SU-DEFECT.md) uses this fact.

## 5. What remains

The [flat-start argument](SU-DYNAMICS.md#flat-start) supplies MSR in addition to the two S-first orders. An identity-link point mass has infinite relative entropy. Neither bound above identifies its finite-time large-rank dynamics. [The rare charge-one preparation](SU-DEFECT.md) has exponentially small probability and requires its own analysis. A proof of the unresolved orders would need control of these singular starts. The disappearance of the determinant alone does not give that control.

## 6. Reproducing the finite-rank checks

The [character calculation](su_checks.py) checks the Gibbs mean and the tilted initial mean. It evaluates the following exact representation formula up to a controlled outer truncation. Put $b=\tau-a$ and $g_a(\alpha)=e^{-a c(\alpha)/2}$. Define a transition $K_F$ from $\alpha$ to the summands $\beta$ of $\alpha\otimes F$ with probabilities $\mathrm{mult}(\beta)\dim\beta/(N\dim\alpha)$. Set $K=(K_F+K_{\bar F})/2$. For $j=1,2$,

```math
\pi[(\mathrm{Re}\,W)^j]=
\frac{\sum_\alpha e^{-b c(\alpha)/2}(K^j g_a)(\alpha)}
{\sum_\alpha e^{-\tau c(\alpha)/2}} .
```

Indeed the complement has normalized character expansion as in section 1. Multiplication by a normalized fundamental character makes one tensor transition. Averaging it with its conjugate takes the real part. Integrating the resulting normalized character under the disk kernel gives $g_a$. The code uses the one-box rule and the Weyl dimension ratio, with full columns of height $N$ removed.

Truncate only the outer sum to Dynkin height $H_\alpha\le h$ as defined in [UNIFORM.md](UNIFORM.md). Since $c(\alpha)\ge H_\alpha/2$ and the transition is stochastic, each raw moment has truncation error at most

```math
2e^{-(b/4-u)(h+1)}
\prod_{j=1}^{N-1}(1-e^{-u\min(j,N-j)})^{-1},\qquad b/4 > u > 0 .
```

This bounds both omitted tails by geometric sums, using the exact moment bounded by one and the truncated denominator at least one. It excludes floating-point roundoff. The code uses $u=b/16$. See [reference output](su-results.txt) and [tests](test_su.py), including independent $SU(2)$ Haar quadrature. These checks concern static inputs. The semigroup arguments establish the limit orders.

[![Finite-rank SU(N) means at total heat area 8. The tilt raises the real mean by about 0.03106 at rank 2 and 0.00170 at rank 8.](finite-rank.png)](LEDGER.md#finite-rank-checks)

The points show initial means from the character sums. Each horizontal position is a different rank. The dashed line marks the analytic limit for this example.

All extensions to dynamics here are research arguments for review. The references supply the indicated equilibrium and fixed-rank inputs.
