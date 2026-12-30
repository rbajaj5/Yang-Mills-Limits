# Keeping the old charge-one condition on SU(N)

[Main result and table](SU.md) · [Previous U(N) example](TORUS.md)

We keep the **same** principal-eigenangle charge $Q$ as in the previous torus experiment, but measure a normalized fundamental disk loop. The trace of the principal angle is $2\pi$ times an integer on every $SU(N)$ face. The event $Q=1$ is a lattice defect. For $SU(2)$ it has probability zero because the two angles cancel almost surely. We take $N\ge3$.

Fix $\tau>0$, an even $m\ge4$, $M=m^2$ and $\delta=\tau/M$. There are positive constants depending on $\tau$ such that, for all sufficiently fine grids uniformly in rank,

```math
c_\tau e^{-4\pi^2 NM/\tau}
\le \pi_{N,m}(Q=1)
\le C_\tau M e^{-NM/(128\tau)} .
```

The upper bound follows from [the charge-zero proof](SU.md#2-why-the-charge-zero-start-commutes). The lower bound is the step needed to control both rank-first limits.

## 1. A change of variables on three faces

For computing joint face class functions we may work with Haar variables $a,b,z_1,\ldots,z_{M-1}$, set $z_M$ by $z_1\cdots z_M=[a,b]$, and weight by $Z_N(\tau)^{-1}\prod_i p_\delta(z_i)$. To see this, test against a product of face class functions, absorb them into the central kernels and convolve the faces along a dual spanning tree as in [the genus-one reduction](TORUS.md#3-lift-the-determinant-angles). The resulting convolution at a commutator is exactly the displayed integral. Denote this auxiliary probability by $\Pi$. We use equality in law of the face conjugacy classes. Each auxiliary marginal is conjugation invariant and has density bounded by $C p_\delta$ by the one-face estimate of [SU.md](SU.md), with $C$ depending only on $\tau$.

Let $E$ require $`\Vert z_i-I\Vert_{\mathrm{op}}<1/2`$ and zero principal charge for each face. By the Brownian path estimate in [UNIFORM.md](UNIFORM.md#3-excursions-of-unitary-brownian-motion), with exit threshold $1/2$, $\Pi(E)\ge3/4$ on all sufficiently fine grids. Indeed for $\delta\le1/2$ the drift is at most $1/4$, and the net proof gives a one-path bound $4\cdot9^{4N}e^{-N/(256\delta)}$ before one-face domination. Sum over $M$ faces and decrease the allowed $\delta$ if necessary.

Set

```math
X=\frac{2\pi i}{3}\mathrm{diag}(1,1,-2,0,\ldots,0),\qquad
D_1=e^X,\quad D_2=D_3=e^{-X/2},\quad D_i=I\ (i>3).
```

The product is identity. The first matrix has three principal angles $2\pi/3$, and the other two each have angles $-\pi/3,-\pi/3,2\pi/3$ on the active coordinates. Their charges are $1,0,0$. With $H_i=D_1\cdots D_i$, $H_0=I$, change variables by

```math
z_i'=H_{i-1}^{-1}z_iH_i .
```

The map preserves product Haar measure in the free coordinates and the total ordered product by telescoping. It is the identity after face three. On $E$, connect $I$ to $z_i$ by the principal exponential path. It stays in $SU(N)$ by zero charge and remains within $1/2$ of $I$. The transformed path is within $1/2$ of $D_i$, whose spectrum has distance at least one from $-1$. No eigenangle crosses the cut. Thus the image of $E$ has exactly $Q=1$.

## 2. Cost of the change

Put $`r_i=p_\delta(z_i)/p_\delta(z'_i)`$ for $i\le3$. Centrality and commutation of $H_{i-1}$ with $D_i$ give $p_\delta(z_i')=p_\delta(z_i D_i)$. By the one-face bound and the integrated Harnack inequality of [Driver–Gordina, Theorem 1.6](https://arxiv.org/pdf/0711.4392#page=3),

```math
\mathbb E_\Pi r_i\le C\int \frac{p_\delta(u)^2}{p_\delta(uD_i)}\,du
\le C e^{d(I,D_i)^2/\delta}
\le C e^{\Vert X_i\Vert^2/\delta},
```

where $X_1=X$ and $X_2=X_3=-X/2$. Use $p=2$, the Ricci lower bound zero for the bi-invariant metric, Haar translation and then square the norm estimate. These Lie algebra elements supply paths, so minimizing logarithms are unnecessary.

By Markov's inequality all three ratios are at most $12 C e^{\Vert X_i\Vert^2/\delta}$ with their respective exponents, except on a set of probability at most $1/4$. Intersect with $E$ to retain probability at least $1/2$. On its image the density is multiplied by $\prod_{i=1}^3r_i^{-1}$. Since $\Vert X\Vert^2=8\pi^2N/3$, the sum of the three squared norms is $4\pi^2N$. This proves the stated lower bound with $c_\tau=(12C)^{-3}/2$.

## 3. Which orders follow?

For $\nu=\pi(\cdot\mid Q=1)$, the entropy is at most $4\pi^2NM/\tau-\log c_\tau$. Therefore [the entropy estimate](SU.md#4-an-entropy-bound-for-a-disk-loop) gives, for fixed heat area $a$ strictly between zero and $\tau$,

```math
\sup_{s\ge0}\left|\nu P_s W-e^{-a(1-N^{-2})/2}\right|
=O_{\tau,a}\left(\sqrt{M/N}\right).
```

This controls rank first on every sufficiently fine fixed mesh, and also joint paths with $m^2=o(N)$. Equilibrium first uses ordinary finite-lattice mixing. The resulting **four orders** all give $e^{-a/2}$, hence $e^{-\tau/8}$ at quarter area.

Taking mesh first at fixed rank is different. Charge one forces a plaquette eigenangle of magnitude at least $2\pi/N$ at every resolution. A uniform small-plaquette approximation of a regular initial field cannot be assumed. The bound grows with the mesh at fixed rank and does not even establish the existence of the transient continuum expectation for these initial laws. **Both mesh-first orders remain unresolved by this proof.**
