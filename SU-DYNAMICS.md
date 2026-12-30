# Fixed-rank continuum step for SU(N)

[Main result and table](SU.md)

The large-rank estimate in [SU.md](SU.md) alone could leave an oscillation in mesh at any fixed rank. Here we justify the inner refinement limit. Work at fixed $N\ge2$ on the unit torus, with $m=2^j$, $\varepsilon=1/m$, and the **fixed** speed of [SU.md](SU.md). Only bounded continuous gauge-invariant functions of finitely many fixed axis-parallel dyadic loop holonomies are needed.

## Conventions and input

Use [Chevyrev–Shen, *Invariant measure and universality of the 2D Yang–Mills Langevin dynamic*](https://arxiv.org/abs/2302.12160), abbreviated CS. Their lattice index corresponds to $j$ here. Their group is fixed. We use the following parts of the paper.

* In [equations (2.1)–(2.5)](https://arxiv.org/pdf/2302.12160#page=11), the edge metric factor is $\varepsilon^{d-2}=1$ in two dimensions. Let $g$ be our metric and use $g_{\mathrm{CS}}=g/(2\tau)$. The [Villain action in section 2.3.1](https://arxiv.org/pdf/2302.12160#page=17) gives the face semigroup $\exp(\varepsilon^2\Delta_{\mathrm{CS}}/4)=\exp(\tau\varepsilon^2\Delta_g/2)$. The action counts each unoriented square once. The generator in (2.5) is then $\tau\mathcal L$, so evaluate their process at $t=s/\tau$.
* Proposition 2.4 identifies the gauge orbits of the original and gauge-fixed lattice dynamics. The Villain potential is smooth at fixed mesh. Theorem 2.12 and Remark 2.14 give **local** convergence for suitable initial data. Global convergence needs an additional step.
* [Theorem 2.16](https://arxiv.org/pdf/2302.12160#page=22) gives a full-support unique invariant probability $\mu$ and reversibility on continuum gauge orbits. Corollary 2.19 gives nonexplosion. Proposition 10.1 gives the strong Feller property. The simply connected case applies to $SU(N)$.

Write $T_s$ for the continuum orbit semigroup with the time conversion just described. In expressions involving lattice and continuum observables we use the same letter for evaluation of the same loop function on either space.

## Consistent tilts

Let $f$ be a fixed bounded continuous gauge-invariant cylinder density of mean one, and $W$ a normalized fundamental loop on a fixed dyadic graph. We claim that for all $s\ge0$,

```math
\lim_{j\to\infty}\int f P_sW\,d\pi_{N,2^j}
=\int f T_s W\,d\mu.
```

**Short interval.** Use the [simply connected proof of CS Theorem 2.16](https://arxiv.org/pdf/2302.12160#page=145), especially (10.4) and the paragraph following (10.6). They sample a common continuum initial field with law $\mu$ on orbits. Its exact edge holonomies give the lattice stationary law on orbits at each resolution. Initial values of the coarse cylinder $f$ agree exactly. At each fixed $`0<t\le1`$ their stopped and restarted approximations converge along a subsequence up to gauge. The same proof starts with any subsequence, and the limiting orbit law is unique. The holonomy continuity argument in the proof of Lemma 10.3 applies to the finitely many fixed line segments. Gauge changes do not affect the observed traces. Bounded convergence with the common initial multiplier $f$ therefore proves the claim for $`0<s\le\tau`$. At zero it is exact. This uses the joint coupling at times zero and $t$, not merely equality of one-time marginals.

**All times.** Both semigroups are reversible. Each cross-correlation on the left has a holomorphic extension $\langle f,e^{-zA_j}W\rangle$ to $`\mathrm{Re}\,z>0`$, where $A_j=-\mathcal L$ is nonnegative self-adjoint. Its modulus is bounded by $\Vert f\Vert_2\Vert W\Vert_2$ independently of $j$ by subdivision consistency. The right side has the same holomorphy by the spectral theorem for the continuum semigroup (stochastic continuity and invariance give strong continuity on $L^2$). By the normal-family theorem, every subsequence has a locally uniformly convergent subsubsequence. The identity theorem forces each limit to equal the continuum correlation throughout the half-plane, since they agree on $(0,\tau)$. This yields convergence for every $s>0$ without using any uniform spectral gap.

**Long times.** Reversibility and uniqueness of the invariant probability imply that the fixed functions in $L^2(\mu)$ are constants. For instance, level sets of a real fixed function are invariant modulo null sets by stationarity and zero mean-square increments. Conditioning on a nontrivial such set would contradict uniqueness. The spectral theorem gives $T_sW\to\mu(W)$ in $L^2(\mu)$. Thus taking equilibrium after refinement gives $\mu(W)$, the finite-rank equilibrium expectation. This finishes the two mesh-first steps in [the main proof](SU.md#3-a-nonstationary-family-that-changes-the-measured-loop).

## Flat start

The point mass on the identity-link configuration requires separate reasoning. The following extends the fixed-rank step to this case.

1. The continuum zero connection and the identity links exactly satisfy the initial convergence hypothesis in CS Theorem 2.12. To pass a fixed finite time, use their gauge resets (10.3) and comparison (10.4) on the desired finite interval. Stop at orbit size $h$ or the $k$-th reset. For fixed $h,k$, the finite-stage proof of (10.4) uses initial convergence, the local theorem, compatibility with gauge transformations and the strong Markov property of the noise. At a reset the lattice representative is changed by the restriction of the continuum gauge transformation. The endpoint comparison from the preceding interval therefore supplies admissible initial data for the next interval. Fresh Brownian increments at each stopping time are independent of the past. One can condition on the reset data and take almost surely converging subsubsequences of initial comparisons before applying the deterministic-input local theorem. The transformed links have the same orbit observables as the ungauged links by Proposition 2.4.
2. In this use of (10.4) the invariant law has already been constructed by CS. For the zero start, remove the stops by **Corollary 2.19**, rather than assuming their stationary estimate (10.6) for deterministic data. The gauge-reset construction does not accumulate before explosion, with the correction specified in footnote 26 of CS and [Chandra–Chevyrev–Hairer–Shen, section 7.3](https://arxiv.org/pdf/2201.03487#page=134). There are therefore finitely many resets on a compact time interval, with the representative bounded on each segment including its left limit at the next reset. Hence the probability of a stop before the target time tends to zero as the bounds are removed. At a reset one may take the left limit immediately before the reset by gauge invariance. The tested trace is bounded. This gives the finite-time continuum expectation from zero along dyadic refinements.
3. For every $x$ and $s_0>0$, $T_{s_0}(x,\cdot)\ll\mu$. Indeed if $\mu(B)=0$, then $T_{s_0}1_B$ is nonnegative, continuous by strong Feller and has integral zero. Full support forces it to vanish everywhere. Truncate the resulting $L^1$ density at a finite level to apply the $L^2$ mixing argument above. The truncation error is bounded uniformly in time by the discarded mass since $|W|\le1$. Thus $T_s W(0)\to\mu(W)$.

This gives refinement → equilibrium → rank from the flat start. The two equilibrium-first orders hold by finite-grid ellipticity. No uniformity in rank for the transient starting from a point is asserted.
