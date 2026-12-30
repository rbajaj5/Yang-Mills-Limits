# A Wilson loop that remembers the initial flux

[Overview](README.md) · [Commuting example](AXIAL.md)

The continuum and equilibrium limits can disagree even at **fixed rank**. We give a proof for a heat-kernel lattice diffusion. The continuum limit below concerns an expectation at a fixed stochastic time. It does not require convergence of the full stochastic process.

## 1. One family of experiments

Fix $\tau>0$ (coupling times total area). Tile an oriented flat torus by an even $m\times m$ grid, $m\ge4$, with $M=m^2$ faces. Take one variable in $G=U(N)$ per unoriented edge, using the inverse for reverse traversal. Let $P_f$ be the consistently oriented plaquette holonomies. With the metric $`N\,\mathrm{Tr}(X^*Y)`$ on the skew-Hermitian Lie algebra, write $p_t$ for the heat kernel of $\Delta/2$ against probability Haar measure. Set

```math
\rho(U)=Z^{-1}\prod_f p_{\tau/M}(P_f),\qquad
d\pi=\rho\,dU,\qquad
\mathcal L=\rho^{-1}\sum_e \mathrm{div}_e(\rho\nabla_e).
```

Here $dU$ is product Haar measure. This is local reversible link Langevin dynamics. Multiplying the generator by a positive factor growing at most polynomially in both $M$ and $N$ also works. Write $P_s$ for its Markov semigroup, indexed by **stochastic time** $s$. Heat-kernel area and stochastic time are separate parameters.

Use principal eigenangles in $(-\pi,\pi]$. Write $`\mathrm{Tr}\,\mathrm{Arg}\,P`$ for their sum, with **no** reduction of that sum modulo $2\pi$. Define

```math
Q=\frac{1}{2\pi}\sum_f \mathrm{Tr}\,\mathrm{Arg}\,P_f,\qquad
D=\text{a fixed quarter-torus square},\qquad
H=\mathrm{Im}\det\mathrm{Hol}(\partial D).
```

The square contains exactly $M/4$ faces and has the induced boundary orientation. All edge determinants cancel over the torus, so $Q$ is integral. The determinant is a one-dimensional representation, so $H$ is the imaginary part of a Wilson loop. Start from $\nu=\pi(\cdot\mid Q=1)$ and let $F_{N,m}(s)=\nu(P_sH)$. This is a nonstationary initial law for the unrestricted lattice process. The event has positive probability. For example, on the first diagonal component take east links $e^{-2\pi i j/M}$ at row $j$ and north links equal to one except on row $m-1$, where they are $e^{2\pi i l/m}$ at column $l$ (zero-based indices). Take identity on the other components. Every counterclockwise plaquette then has one angle $2\pi/M$ and all others zero. A neighborhood has the same integer charge.

**Result.** For every fixed $N\ge1$,

```math
\lim_{m\to\infty}\lim_{s\to\infty} F_{N,m}(s)=0,\qquad
\lim_{s\to\infty}\lim_{m\to\infty} F_{N,m}(s)=e^{-3\tau/32}.
```

The [uniform bounds](UNIFORM.md) also give the rank-first cases. **Both orders starting with equilibrium give zero. All four orders starting with rank or refinement give $e^{-3\tau/32}$.** The first limit in this sentence is the innermost limit in the formulas.

## 2. Equilibrate before refining

For fixed $m,N$ this is an elliptic diffusion with a smooth strictly positive density on a compact connected manifold. The weighted Laplacian is self-adjoint in $L^2(\pi)$ and has only constants in its kernel, by the gradient form. The spectral theorem gives convergence to the mean. Entrywise conjugation preserves the law and reverses $H$, so $\pi(H)=0$. In particular the inner time limit vanishes identically.

## 3. Lift the determinant angles

Here is the equilibrium input, including why the nonabelian part does not change the conditional Gaussian calculation. On the covering group use

```math
SU(N)\times\mathbb R\longrightarrow U(N),\qquad (S,x)\longmapsto e^{ix/N}S.
```

The central generator $iI/N$ has norm one and is orthogonal to $\mathfrak{su}(N)$. The lifted heat kernel thus splits into the $SU(N)$ kernel and the real Gaussian density $\varphi_t$ of variance $t$. For $N=1$ use a trivial special unitary factor.

For each face, attach an auxiliary group Brownian bridge of duration $\tau/M$ from identity to $P_f$, independently given all links. Let $x_f$ be the final value of its continuously lifted determinant angle, starting at zero. Thus $\exp(ix_f)=\det P_f$. Under $\pi$ the **joint law of the lifts** is as follows.

1. Draw $k\in\mathbb Z$ with weights proportional to

```math
e^{-2\pi^2 k^2/\tau} B_N(k),\quad
B_N(k)=\int_{G^2}p^{SU(N)}_\tau
\left(e^{-2\pi ik/N}[a,b]\right)\,da\,db.
```

2. Given $k$, draw $M$ real independent $\mathcal N(0,\tau/M)$ variables conditioned on sum $2\pi k$ in the Gaussian bridge sense. Call the resulting variables $x_f$. Use the resulting real values without reducing them modulo $2\pi$.

**Derivation.** Test against a product of bounded functions $h_f(x_f)$. The weighted face kernel is the density of the endpoint of ordinary group Brownian motion weighted by $h_f$ of its lifted angle. This follows by conditioning on the endpoint. The kernel is central by conjugation invariance. Integrating out an edge shared by two faces merges their kernels by group convolution, as follows directly by Haar substitution in $`\int K_1(Au)K_2(u^{-1}B)\,du`$. Merge along a dual spanning tree. Gauge fixing a remaining primal spanning tree leaves two independent Haar integrations with boundary word a commutator. Reversing its convention only exchanges the two Haar variables. This is the genus-one reduction in [Lévy, section 4](https://arxiv.org/pdf/math-ph/0501014#page=21), applied to weighted central kernels.

Convolution commutes with pushing measures forward from the cover. Before projection, each weighted kernel is a product of the special unitary heat kernel and $\varphi_{\tau/M}(x)h_f(x)$. Their convolution is the product of $p_\tau^{SU(N)}$ and the real convolution of those weighted Gaussian densities. The lifts of the commutator have coordinates $(e^{-2\pi ik/N}[a,b],2\pi k)$. Summing the lifted density there gives the two steps above after division by the unweighted integral. The common Haar normalization cancels. One may first take continuous $h_f$ and then use uniqueness of measures.

**The key estimate.** By the [uniform bounds](UNIFORM.md), $\Pr(k=1)\ge c_\tau>0$. Outside an exceptional event of probability at most

```math
\varepsilon_{N,M}=C_\tau M\exp(-NM/(128\tau)),
```

all plaquettes have eigenangles in $(-\pi/3,\pi/3)$ and $`\mathrm{Tr}\,\mathrm{Arg}\,P_f=x_f`$. Thus $Q=k$ there, and $\pi(Q=1)\ge c_\tau-\varepsilon_{N,M}$. These estimates hold for all sufficiently large $m$ depending only on $\tau$. The exceptional probability tends to zero when either $m$ or $N$ goes to infinity with the other fixed on this range. Small fixed grids play no role in an iterated rank-first limit followed eventually by refinement.

## 4. Why fixed time preserves the initial condition in the limit

Let $`f=\mathbf 1_{\{Q=1\}}`$. Choose a smooth real function $\theta$ on the circle agreeing with the principal argument on the closed arc $|\mathrm{Arg}|\le\pi/2$, and a smooth $0\le\chi\le1$ supported in $(1/2,3/2)$ with $\chi(1)=1$. Put

```math
g=\chi\left((2\pi)^{-1}\sum_f\mathrm{Tr}\,\theta(P_f)\right).
```

Here the trace uses spectral functional calculus. When all eigenangles are strictly inside the arc, $g=f$ and $g$ is locally constant. The derivative of $`\mathrm{Tr}\,\theta(P)`$ along $P X$ is $-i\mathrm{Tr}(\theta'(P) X)$, where the prime denotes angular differentiation. This identity follows first for Fourier polynomials by trace cyclicity, then for smooth functions by approximation. Cauchy–Schwarz bounds it by $\Vert \theta'\Vert_\infty$ for $`N\,\mathrm{Tr}(X^*X)=1`$. Each edge affects only two faces, and multiplication and inversion preserve the metric. There are $2M$ edges, so

```math
\Vert g-f\Vert_2^2\le \varepsilon_{N,M},\qquad
\mathcal E(g,g)=\int\sum_e|\nabla_e g|^2\,d\pi\le C M\varepsilon_{N,M}.
```

For the reversible semigroup, $(1-e^{-s u})^2\le s u$ for $u\ge0$ gives $\Vert (P_s-I)g\Vert_2\le\sqrt{s\mathcal E(g,g)}$. By self-adjointness and contraction,

```math
|F_{N,m}(s)-F_{N,m}(0)|
\le \frac{\Vert H\Vert_2}{\pi(Q=1)}
\left(2\Vert g-f\Vert_2+\sqrt{s\mathcal E(g,g)}\right).
```

This vanishes for every fixed $s$ when either rank or refinement is taken first. It even vanishes for polynomially growing $s$ in the joint limit. It bounds a change in a conditional expectation. It makes no claim about every path avoiding the branch cut.

## 5. Evaluate the surviving signal

By determinant cancellation $H=\sin(\sum_{f\subset D}x_f)$ exactly, including when individual angles wrap. Conditioning on $Q=1$ can be replaced in this bounded expectation by conditioning on $k=1$ with an error tending to zero. For a face fraction $r$, the sum under that bridge is normal with mean $2\pi r$ and variance $\tau r(1-r)$. Its sine expectation is

```math
\sin(2\pi r)e^{-\tau r(1-r)/2}.
```

At $r=1/4$ this gives $e^{-3\tau/32}$, independently of the rank. Taking $s\to\infty$ afterwards leaves that value unchanged.

## 6. A charge-zero variant

For a start in $\pi(\cdot\mid Q=0)$ take the **real** part of the same determinant loop. The four orders with rank or mesh first still give $e^{-3\tau/32}$. With time first, the equilibrium mean is obtained by averaging the bridge result over $k$, with no mesh error. As $N\to\infty$, $B_N(k)/B_N(0)\to1$ for each fixed $k$ by the same estimate as in [the appendix](UNIFORM.md), with a factor $k^2$. The ratios are bounded by one. Dominated convergence yields the strictly smaller value

```math
e^{-3\tau/32}\,
\frac{\sum_{k\in\mathbb Z}e^{-2\pi^2 k^2/\tau}\cos(\pi k/2)}
{\sum_{k\in\mathbb Z}e^{-2\pi^2 k^2/\tau}} .
```

Strictness follows from the positive weight at $k=1$. The initial ensemble is still conditional equilibrium, distinct from starting at the zero connection.

## Scope

The unrestricted finite lattice can mix between flux sectors. Refinement at fixed time preserves the effect of conditioning on one sector. This mechanism uses the determinant of $U(N)$, which is trivial on $SU(N)$. The result does not imply failure of commutation within a fixed bundle, for a flat initial field, or for the normalized fundamental trace. The invariant-law theorem for the continuum Langevin dynamics on the trivial bundle in [Chevyrev–Shen, Theorem 2.16](https://arxiv.org/abs/2302.12160) concerns a different setup.

The sector reduction draws on [Lévy, *Discrete and continuous Yang–Mills measure for non-trivial bundles over compact surfaces*](https://arxiv.org/abs/math-ph/0501014), especially sections 2 and 4. The semigroup comparison and the choice of quarter-area observable are arguments given here. For related numerical work see [*Topology in 2D non-Abelian Lattice Gauge Theories*](https://arxiv.org/abs/2411.11593).
