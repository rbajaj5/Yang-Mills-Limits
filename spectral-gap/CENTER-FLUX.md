# Center flux and the Langevin gap on a two-dimensional torus

[Overview](../README.md) · [Seven-page PDF](Center-Flux.pdf) · [LaTeX source](Center-Flux.tex) · [Checks](#reproduce) · [Audit questions](#audit-questions)

**Proposed proof for review.** The two results below use the same local Langevin speed. The difference is whether the equilibrium measure includes one choice of ’t Hooft flux or a mixture of choices.

| Argument | Where to check it |
|---|---|
| SU(N) lower bound, including a fixed central twist | [Bridge coordinates](#2-a-fixed-twist-is-a-heat-bridge), [geometry](#3-why-the-bridge-has-no-second-well) and [Poincaré recursion](#4-from-midpoint-estimates-to-the-gap) |
| PSU(N) exponent at fixed rank | [Quotient measure, test function and overlap](#5-the-cost-of-changing-the-flux) |
| Finite SO(3) estimates | [Sign product and interval bounds](#6-a-numerical-bound-for-so3) |
| PSU(N) upper bound uniform in rank at heat area 8 | [Character bounds and cutoff](#7-what-survives-as-rank-grows) |

## 1. Proposed result at fixed rank

Fix $`N\ge2`$ and heat area $`\tau\gt 0`$. On the $`m\times m`$ square torus with even $`m\ge4`$, put $`M=m^2`$ and $`\delta=\tau/M`$. Let $`\gamma_k`$ denote the spectral gap with a fixed central twist $`k\in\mathbb{Z}/N\mathbb{Z}`$ on a single face of the $`\mathrm{SU}(N)`$ model. The ordinary model has $`k=0`$. Let $`\bar\gamma`$ denote the gap for the $`\mathrm{PSU}(N)=\mathrm{SU}(N)/\mathbb{Z}_N`$ model with all sectors included.

**Fixed twist, including ordinary SU(N).** For some $`C=C(N,\tau)`$,

```math
e^{-C(1+\log M)^2}\ \le\ \gamma_k\ \le\ C m .
```

**All-sector PSU(N).** As the mesh is refined,

```math
\log\bar\gamma=-\frac{\pi^2(N-1)}{2\tau}\,M+O_{N,\tau}\big((1+\log M)^2\big).
```

Both comparisons apply on the full link space and on gauge-invariant functions. The first still allows the gap to tend to zero. It rules out an upper bound of order $`\exp(-cM)`$ at fixed rank for ordinary $`\mathrm{SU}(N)`$. Its constants need not be uniform as $`N`$ grows.

### Where the exponential comes from

The nearest distinct central lifts are $`D=2\pi\sqrt{N-1}`$ apart. A plaquette halfway between them pays heat-kernel cost $`D^2/(8\delta)`$. A test function detects this cost from above. Overlap of neighboring twisted laws gives the reverse estimate once mixing within a single twist has been controlled.

### Why a fixed twist is different

A fixed twist changes the boundary condition. There is no random choice of global flux for a test function to detect. In the quotient heat-kernel measure, distinct twists have positive weights at every refinement. Their labels can be inferred from the links with very small error. The test in section 5 uses only those links.

### What this says about the experiments

For $`\mathrm{SO}(3)=\mathrm{SU}(2)/\{\pm I\}`$ at $`\tau=8`$ the explicit $`8\times8`$ upper bound is $`1.92\times10^{-11}`$ (section 6). The [existing simulations](https://github.com/rbajaj5/Yang-Mills-Limits/blob/f7845097ad933f2c44abe9df38c2fcebb6af9dd1/spectral-gap/README.md) use $`\mathrm{SU}(2)`$. Their fundamental trace changes sign when one boundary lift is multiplied by $`-I`$ and does not define an undressed $`\mathrm{SO}(3)`$ Wilson loop. These bounds concern stochastic time. They give no physical Hamiltonian mass gap or new ordering of the three limits.

## 2. A fixed twist is a heat bridge

Use probability Haar measure, metric $`N\mathrm{Tr}(X^*Y)`$ on $`\mathfrak{su}(N)`$, and heat kernel $`p_t`$ for $`\Delta/2`$. Write $`z=e^{2\pi i/N}I`$, $`\omega=e^{2\pi i/N}`$. For consistently oriented face holonomies $`P_f`$ and a distinguished last face $`*`$, define

```math
\mathrm{d}\mu_k=Z_k^{-1}p_\delta(z^kP_*)\prod_{f\ne *}p_\delta(P_f)\,\mathrm{d} U,\qquad
\mathcal{E}_\mu(F)=\int\sum_e|\nabla_e F|^2\,\mathrm{d}\mu .
```

The gap is the infimum of $`\mathcal{E}_\mu(F)/\mathrm{Var}_\mu F`$ over nonconstant smooth functions, equivalently the form domain. The link generator is $`\rho^{-1}\sum_e\mathrm{div}_e(\rho\nabla_e)`$ for density $`\rho`$. For complex tests sum the real and imaginary variances and energies.

### Coordinates with controlled distortion

Index rows and columns modulo $`m`$ from zero. Write $`X_{ij},V_{ij}`$ for east and north links. Fix a spanning tree by setting $`X_{ij}=I`$ for $`i\lt m-1`$ and $`V_{0j}=I`$ for $`j\lt m-1`$. Store the gauge coordinates at all vertices except the root. Set $`H_j=X_{m-1,j}`$, $`A=H_0`$, $`B=V_{0,m-1}`$. Then

```math
P_{ij}=X_{ij}V_{i+1,j}X_{i,j+1}^{-1}V_{ij}^{-1},\qquad
P_{m-1,j}\cdots P_{0,j}=H_jV_{0j}H_{j+1}^{-1}V_{0j}^{-1}.
```

In increasing row order and decreasing column order let $`Y_l`$ be the prefix product of the first $`l`$ faces. Thus $`Y_0=I`$ and $`Y_M=[A,B]=ABA^{-1}B^{-1}`$. The inverse formulas are

```math
H_j=Y_{jm}^{-1}A,\qquad
V_{ij}=Y_{(j+1)m-i}^{-1}Y_{(j+1)m}V_{0j}\quad (i\ge1).
```

Given the handles $`A,B`$, first recover the $`H_j`$ from row endpoints, then the vertical links from unused interior prefixes. Each step preserves Haar measure by inversion and translation. Tree gauge has the same property by successive changes at vertices. Undoing it adds two gauge letters per link. Each reconstructed link is a word of bounded length, even after replacing $`Y_M`$ by the commutator. Bi-invariance and Cauchy–Schwarz bound the squared differential norm of the reconstruction by $`CM`$ after summing over $`2M`$ links.

### The resulting conditional law

Keep $`Y_M=[A,B]`$ in the inverse formulas. For the density put $`W_l=Y_l`$ for $`0\le l\lt M`$ and $`W_M=z^k[A,B]`$. Then $`W_{l-1}^{-1}W_l`$ gives the ordinary faces up to the last one, where it gives $`z^kP_*`$. Conditional on the handles, the interior density is

```math
p_\tau(z^k[A,B])^{-1}\prod_{l=1}^{M}p_\delta(W_{l-1}^{-1}W_l).
```

This is an $`M`$-step heat bridge of step $`\delta`$. Convolution leaves independent Haar gauge coordinates and a handle law proportional to $`p_\tau(z^k[A,B])\,\mathrm{d} A\,\mathrm{d} B`$. Hence $`Z_k=\int p_\tau(z^k[A,B])\,\mathrm{d} A\,\mathrm{d} B\gt 0`$ is independent of $`M`$.

Integrating all increments but one shows that each corrected face, for class functions, has density relative to $`p_\delta`$ bounded above and below by positive constants at fixed $`N,\tau`$. Indeed its remaining factor is an average of $`p_{\tau-\delta}`$ divided by $`Z_k`$. Compactness suffices since $`\tau-\delta\ge\tau/2`$.

## 3. Why the bridge has no second well

Write $`d`$ for the bi-invariant distance and $`b=N^2-1`$ for the dimension. Constants in sections 2–5 may depend on $`N,\tau`$. For $`0\lt t\le\tau`$ we use the following bounds, denoted by (1) below.

```math
c\,t^{b/2}e^{-d(x,y)^2/(2t)}\le p_t(x^{-1}y)
\le C\,t^{-b}e^{-d(x,y)^2/(2t)},\qquad
|\nabla\log p_t|\le C/t .
```

The last estimate follows from [Hsu, Theorem 1.1](https://sites.math.northwestern.edu/~ehsu/Derivatives%20of%20Heat%20Kernel%20On%20Manifold.pdf). Here is a short justification of the first two bounds. Ricci curvature is nonnegative. In the $`\Delta/2`$ clock the [Li–Yau Harnack inequality](https://fabricebaudoin.blog/2013/09/18/lecture-17-the-parabolic-harnack-inequality/) compares an earlier value at $`s`$ to a later one at $`t`$ with factor $`(t/s)^{b/2}\exp(d^2/(2(t-s)))`$. Compare $`p_{t^2}(I)\ge1`$ (convolution and Cauchy–Schwarz) with $`p_t(x^{-1}y)`$ for $`t\le1/2`$. Bounded diameter absorbs the exponent difference.

For the upper bound, shift the endpoints into radius-$`t`$ balls $`U,V`$ at $`x,y`$, each time adding $`t^2`$. Harnack costs a constant. For $`T=t+2t^2`$, the integrated kernel between these balls is at most

```math
\sqrt{|U||V|}\,\exp(-d(U,V)^2/(2T)).
```

Indeed for the heat semigroup $`P_T`$, differentiating the weighted squared norm and completing the square gives $`\|e^{a\phi}P_T e^{-a\phi}\|_{2\to2}\le e^{a^2T/2}`$ when $`|\nabla\phi|\le1`$. Use distance from $`U`$ and optimize $`a`$. Divide by both volumes, use $`|U|,|V|\asymp t^b`$ and $`d(U,V)\ge(d(x,y)-2t)_+`$. Compactness handles larger times.

### All strict nonempty sublevels are connected

For $`1/3\le r\le2/3`$ and arbitrary endpoints $`u,v`$, put

```math
V(x)=d(u,x)^2/r+d(x,v)^2/(1-r).
```

The minimum value is $`d(u,v)^2`$, by Cauchy–Schwarz and a constant-speed minimizing geodesic. We show that all local minima attain this value, including when $`v`$ is in the cut locus of $`u`$.

A local minimum $`x`$ gives a locally energy-minimizing path by joining the two minimizing arcs at time $`r`$. Any nearby path has energy at least $`V`$ of its time-$`r`$ point. Smoothing a corner would strictly lower the energy, so the path is a single geodesic $`u\exp(itH)`$ with $`H`$ traceless Hermitian.

The eigenangle spread of $`H`$ is at most $`2\pi`$. Otherwise at time $`2\pi/\mathrm{spread}(H)\lt 1`$ the two extreme eigenvalues of the exponential coincide. In coordinates based at $`u`$, conjugate the initial segment by a small rotation of the extreme eigenvectors. This keeps both endpoints of that segment and its energy, but creates a corner. Shortening near the corner contradicts local minimality.

Spread at most $`2\pi`$ implies a globally minimizing logarithm. Any other traceless logarithm, after rotations in equal-eigenvalue blocks, shifts angles $`\theta_j`$ by $`2\pi n_j`$, $`\sum n_j=0`$. Then $`\sum n_j\theta_j\ge-\pi\sum|n_j|`$ and $`\sum n_j^2\ge\sum|n_j|`$. Equality in the norm comparison only swaps extreme angles within a common exponential eigenspace. All minimizing logarithms of $`u^{-1}v`$ thus form one connected orbit under block unitary conjugation. Their time-$`r`$ points are connected. Each component of $`\{V\lt a\}`$ contains a local minimum by compactness of its closure and boundary value $`a`$. Hence there is only one component.

## 4. From midpoint estimates to the gap

For $`n\ge2`$, consider a bridge of duration $`T=n\delta`$ split after $`j=\lfloor n/2\rfloor`$ steps, with $`r=j/n`$. The midpoint density is proportional to $`p_{rT}(u^{-1}x)p_{(1-r)T}(x^{-1}v)`$. Its Poincaré constant $`D_T`$, in the ordinary metric at $`x`$, satisfies $`D_T\le C(1+T^{-K})`$ for a finite $`K`$, uniformly over the two endpoints.

### A polynomial bound for one split

For small $`T`$, (1) compares the unnormalized density to $`e^{-V/(2T)}`$ between factors $`cT^b`$ and $`CT^{-2b}`$. Comparison of variance, written as the best constant approximation in squared norm, and energy thus costs at most $`CT^{-3b}`$. For the exponential weight take a maximal $`T`$-separated net including a global minimum. There are $`L\le CT^{-b}`$ centers. Use radius-$`2T`$ balls $`B_i`$ and their Haar means $`f_i`$.

From center $`i`$ to the minimum take a path in $`\{V\lt V(x_i)+T\}`$ using section 3. The open sublevel is path-connected. Extract a simple chain of at most $`L`$ overlapping balls along it. All radius-$`7T`$ enlargements along this chain have $`V\le V(x_i)+CT`$, since $`V`$ has a uniform Lipschitz bound. For neighbors $`j,k`$ the local Haar Poincaré inequality on the enlargement $`B'_j`$ gives

```math
|f_j-f_k|^2\le CT^{2-b}\int_{B'_j}|\nabla f|^2\,\mathrm{d} x .
```

This follows by subtracting the enlarged-ball mean, using the two ball volumes and the Euclidean ball inequality in normal coordinates. Telescope along the chain, bounding the squared sum by $`L`$ times the sum of squares. Multiplication by the weight of $`B_i`$, at most $`CT^b e^{-V(x_i)/(2T)}`$, absorbs the cost of converting the gradients back to weighted integrals. Adding the within-ball terms and summing over $`i`$ costs at most $`CL^3 T^2`$ times the weighted energy. Since $`L\le CT^{-b}`$, after density comparison $`K=6b`$ suffices for this step. For $`T`$ bounded away from zero compare to Haar directly.

### Iterating conditional variance

Let $`C_n`$ be the worst interior Poincaré constant for $`n`$ steps, $`C_1=0`$. At the midpoint $`x`$ the two bridges are conditionally independent, with joint constant at most $`D=\max(C_j,C_{n-j})`$ by tensorization. For $`h(x)=\mathbb{E}[F\mid x]`$, differentiation gives the conditional mean of $`\nabla_x F`$ plus a covariance with the logarithmic derivative of the two incident step kernels. The normalizing derivative cancels in this covariance. By (1),

```math
|\nabla h|^2\le 2\mathbb{E}[|\nabla_x F|^2\mid x]+ C\delta^{-2}\mathrm{Var}(F\mid x).
```

Total variance now gives $`C_n\le 2D_T+(1+C\delta^{-2}D_T)D`$. Each level costs at most a polynomial in $`M`$ for $`1+C_n`$, over at most $`\lceil\log_2 M\rceil`$ levels. In particular,

```math
1+C_M\le [C(1+M)^K]^{\lceil\log_2 M\rceil}
\le \exp\{C'(1+\log M)^2\}
```

after enlarging $`K`$ and $`C`$. Tensorization takes the maximum of the two child constants, so the two branches do not multiply one another.

Repeat once for the two handles. Their marginal has bounded density ratio to Haar and only the final step depends on them, with score $`O(1/\delta)`$. Tensorize with the independent gauge coordinates and use the $`CM`$ distortion in section 2. This proves the claimed lower bound. For the upper bound use $`\Re\mathrm{Tr} A/N`$, a closed row loop with variance bounded below and only $`m`$ link derivatives of bounded size.

## 5. The cost of changing the flux

With probability Haar measure the quotient heat kernel lifted to $`\mathrm{SU}(N)`$ is

```math
\bar p_\delta(P)=N^{-1}\sum_{a=0}^{N-1}p_\delta(z^aP).
```

Expand its product over faces. A change of link lift shifts two adjacent face labels by opposite amounts. Along a dual spanning tree this moves every label to the last face, retaining just $`k=\sum_f a_f\bmod N`$. There are $`N^{M-1}`$ labelings per $`k`$. This is the finite-cover decomposition of [Lévy, equations (14)–(16)](https://arxiv.org/pdf/math-ph/0501014#page=11). The label represents the ’t Hooft class in $`H^2(T^2,\mathbb{Z}_N)`$. For any lifted quotient observable, its law and integrated squared gradient are those of the mixture

```math
\sum_{k=0}^{N-1}\alpha_k\mu_k,\qquad
\alpha_k=Z_k\big/\sum_l Z_l .
```

Link translations are isometries and the covering is locally isometric. The auxiliary label is integrated out. Keeping it as a permanently frozen state variable would instead give a reducible process.

### Upper bound by a test on the links alone

The traceless logarithm criterion in section 3 gives $`d(I,z^j)^2=4\pi^2 j(N-j)`$ for $`0\le j\lt N`$, by subtracting $`2\pi`$ from $`j`$ of the angles $`2\pi j/N`$. Thus the least nonzero distance is $`D=2\pi\sqrt{N-1}`$. On the disjoint open balls of radius $`D/2`$ about $`z^j`$, put

```math
\phi(P)=\omega^j\min\{1,(D/2-d(P,z^j))/\delta\},\qquad F=\prod_f\phi(P_f).
```

Set $`\phi=0`$ elsewhere. It is a Lipschitz class function and $`\phi(zP)=\omega\phi(P)`$, so the product descends. Under $`\mu_k`$, $`F=\omega^{-k}`$ if all corrected faces have distance below $`D/2-\delta`$ from $`I`$. Each fails with probability at most $`C\delta^{-b}e^{-D^2/(8\delta)}`$ by (1) and section 2. Hence $`\mathrm{Var} F`$ tends to $`\mathrm{Var}_\alpha(\omega^{-k})\gt 0`$. A link derivative has norm at most $`2/\delta`$ and vanishes unless an incident face fails. Consequently $`\bar\gamma\le CM\delta^{-b-2}e^{-D^2/(8\delta)}`$.

### Lower bound by overlap

Write $`\eta_k=\int\min(\mathrm{d}\mu_k,\mathrm{d}\mu_{k+1})`$, using densities on the common lifted space. Only the last kernel and normalization differ. Integrating the other faces as in section 2 gives

```math
\eta_k\ge c\int\min(p_\delta(x),p_\delta(zx))\,\mathrm{d} x
\ge c'\delta^{3b/2}e^{-D^2/(8\delta)}.
```

Use a radius-$`\delta`$ ball about a midpoint from $`I`$ to $`z^{-1}`$ in (1). For $`m_k=\mathbb{E}_{\mu_k}F`$, integration against the common part gives $`\eta_k|m_k-m_{k+1}|^2\le2(\mathrm{Var}_{\mu_k}F+\mathrm{Var}_{\mu_{k+1}}F)`$. Telescope along the finite cycle and apply total variance. The mixture variance is bounded by $`C_N'(\min_k\eta_k)^{-1}\sum_k\alpha_k\mathrm{Var}_{\mu_k}F`$, where the constant may depend on $`\tau`$. Applying section 4 to each term gives

```math
\bar\gamma\ge c\,\delta^{3b/2}
\exp\!\left(-D^2/(8\delta)-C(1+\log M)^2\right).
```

Together the bounds give the claimed coefficient $`D^2/(8\tau)`$ of $`M`$ in $`-\log\bar\gamma`$.

## 6. A numerical bound for SO(3)

At $`\tau=8`$, set $`\delta=8/M\le1/2`$, $`w=\delta/\pi`$, $`a=\pi/2-w`$. For a lift of a face to $`\mathrm{SU}(2)`$ write $`\theta=\arccos(\mathrm{Tr} P/2)\in[0,\pi]`$. The distance from $`I`$ is $`2\theta`$. A real-valued test is

```math
F=\prod_f\mathrm{clip}\!\left(\frac{\pi/2-\theta(P_f)}{w},-1,1\right).
```

Each factor changes sign under $`P\mapsto-P`$. Flipping a link changes two signs. Thus $`F`$ is well-defined on $`\mathrm{SO}(3)`$ links. In component $`k`$ use corrected faces as in section 2. Outside the event that a corrected $`\theta`$ reaches $`a`$, the product equals $`(-1)^k`$.

### A one-face probability

For dimension $`n\ge1`$ the $`\mathrm{SU}(2)`$ character is $`\sin(n\theta)/\sin\theta`$ and the heat multiplier is $`e^{-\delta(n^2-1)/8}`$. In the sum over both twists the odd dimensions survive. Write $`S(t)=\sum_{n\ \mathrm{odd}}e^{-t(n^2-1)/8}`$. The complementary punctured torus contributes at most $`S(8-\delta)/S(8)\le (1-e^{-(8-\delta)})^{-1}`$ to the corrected one-face density relative to heat measure. This follows by the commutator integration in section 7 and $`|\chi_n|/n\le1`$. Similarly

```math
|\mathbb{E}_\alpha(-1)^k|=\frac{\sum_{n\ \mathrm{even}}e^{-(n^2-1)}}{S(8)}
\le c_0=\frac{e^{-3}}{1-e^{-12}}.
```

By Poisson summation of the differentiated Gaussian series the radial heat density is

```math
\frac{2}{\pi} e^{\delta/8}\sqrt{\frac{8\pi}{\delta}}\frac{2}{\delta}\sin\theta
\sum_{l\in\mathbb{Z}}(\theta+2\pi l)e^{-2(\theta+2\pi l)^2/\delta}.
```

For $`l\gt 0`$ the pair $`\pm l`$ has nonpositive sum since $`x e^{-2x^2/\delta}`$ decreases on $`[\pi,\infty)`$. Keep only $`l=0`$, use $`\sin\theta\le1`$ and integrate from $`a`$ to infinity. Averaging over both twists with weights $`\alpha_k`$, the failure probability of each corrected face is at most

```math
p=\frac{\sqrt{8\pi/\delta}\,\exp(\delta/8-2a^2/\delta)}{\pi(1-e^{-(8-\delta)})}.
```

Now $`\mathrm{Var} F\ge 1-Mp-(c_0+2Mp)^2`$. Each face contributes a derivative of norm at most $`1/(2w)`$ on its taper only. Bound the squared sum of the two incident contributions by twice the sum of their squares, then count four links per face. This gives $`\mathcal{E}(F)\le 2Mp/w^2`$. On the $`8\times8`$ grid, $`p\lt 2.365\times 10^{-16}`$ and $`\mathrm{Var} F\gt 0.99752`$. Here the test has appreciable variance because both signs have appreciable probability. Under a single fixed twist the test instead converges in probability to one specific sign.

Divide the energy bound by the variance lower bound. The [interval verifier](so3_verify.py) checks the outward rounding at heat area 8.

| Grid | SO(3) gap upper bound |
|---|---:|
| 4 × 4 | 1.07 |
| 6 × 6 | 8.05 × 10⁻⁵ |
| 8 × 8 | 1.92 × 10⁻¹¹ |

## 7. What survives as rank grows

Here is a separate estimate uniform in $`N\ge2`$ for the quotient, at $`\tau=8`$. For all sufficiently fine grids with a threshold independent of rank,

```math
\bar\gamma\le C\,\frac{M}{N}\exp\!\left(-\frac{NM}{128\tau}\right).
```

The proof uses the [torus character and Brownian estimates](https://github.com/rbajaj5/Yang-Mills-Limits/blob/f7845097ad933f2c44abe9df38c2fcebb6af9dd1/UNIFORM.md) with the scalar noise direction removed. The sharp fixed-rank proof in section 5 has rank-dependent constants.

### Flux variance

For irreducible $`\mathrm{SU}(N)`$ representations $`\lambda`$ write $`d_\lambda`$ for dimension, $`q_\lambda`$ for the central exponent, $`c_\lambda`$ for the Casimir and $`\chi_\lambda`$ for the character. Two Haar integrations give $`\mathbb{E}\chi_\lambda([A,B])=1/d_\lambda`$ by Schur orthogonality. Thus

```math
Z_k(t)=\sum_\lambda\omega^{kq_\lambda}e^{-tc_\lambda/2},\quad Z_k=Z_k(8),\qquad
Z_0(t)\le\prod_{j\ge1}(1-e^{-tj/4})^{-2}.
```

Indeed for Dynkin labels $`l_j`$, $`c_\lambda\ge\sum_j j(N-j)l_j/N\ge\sum_j\min(j,N-j)l_j/2`$ by the [special-unitary Casimir formula](https://arxiv.org/pdf/1911.07010#page=2). For $`t=8`$ the product is bounded by $`((1-e^{-2})/(1-2e^{-2}))^2\lt 1.41`$ using $`\prod(1-b_j)\ge1-\sum b_j`$. Hence $`0.59\lt  Z_k\lt 1.41`$ by separating the trivial term. The weights $`\alpha_k`$ dominate a fixed multiple of uniform, so $`\mathrm{Var}_\alpha(\omega^{-k})`$ stays positive uniformly. For a corrected face, integrating the other faces gives a density relative to $`p_\delta(x)`$ of

```math
Z_k^{-1}\sum_\lambda \omega^{kq_\lambda}e^{-(8-\delta)c_\lambda/2}
\frac{\chi_\lambda(x^{-1})}{d_\lambda}
\le Z_0(8-\delta)/Z_k.
```

This uses $`|\chi_\lambda|/d_\lambda\le1`$. Averaging with weights $`\alpha_k`$ cancels all terms except $`q_\lambda=0\bmod N`$, as used in section 6.

### An operator-norm cutoff

Let $`b(h)`$ vanish unless the sum of principal eigenangles is zero. There set it equal to $`\mathrm{clip}(5-4\|h-I\|_{\mathrm{op}},0,1)`$. Within distance $`5/4\lt \sqrt2`$ all eigenangles lie in $`(-\pi/2,\pi/2)`$ and their sum is locally constant. Two distinct central translates cannot both qualify. The angle differences would all be the same in $`(-\pi,\pi)`$, with sum zero. Use $`\phi(P)=\sum_{j=0}^{N-1}\omega^j b(z^{-j}P)`$ in the product in section 5. Its differential norm is at most $`4/\sqrt N`$ almost everywhere by the chosen metric.

For an ordinary $`\mathrm{SU}(N)`$ Brownian face, staying within operator distance one of $`I`$ throughout $`[0,\delta]`$ guarantees $`b=1`$ by continuity. The drift norm is at most $`1/2`$, and real and imaginary scalar martingale entries between unit vectors have brackets at most $`\delta/N`$. A $`1/4`$-net in each complex unit sphere costs at most $`9^{4N}`$ pairs. An exit for $`\delta\le1`$ requires a net entry of modulus at least $`1/4`$, hence a real component of magnitude at least $`1/(4\sqrt2)`$. The exponential martingale inequality bounds exit probability by $`4\cdot9^{4N}e^{-N/(64\delta)}\le4e^{-N/(128\delta)}`$ for $`\delta\le1/(512\log9)`$. Apply the face domination to the endpoint failure. If $`p`$ bounds this probability, the squared $`L^2`$ error from $`\omega^{-k}`$ under the joint mixture is at most $`4Mp`$. It tends to zero uniformly in $`N`$. Each link derivative is bounded by $`8/\sqrt N`$ and can be nonzero only on a two-face exception. Thus $`\mathcal{E}(F)\le256Mp/N`$, giving the claimed estimate.

**Method note.** [Eberle's local loop-space argument](https://doi.org/10.1016/S0021-7824(03)00003-5) also uses bridge bisection. Sections 3–4 work with finite skeletons and do not assume a gap on pinned path space.

## Reproduce

From the repository root with Python 3.12, run

```sh
cd spectral-gap
python -m pip install numpy==2.3.5 mpmath==1.3.0
python check_coordinates.py
python so3_verify.py
```

[check_coordinates.py](check_coordinates.py) tests noncommuting matrices at ranks 2 through 5 and widths 4, 6 and 8. It checks the row products, inverse map, each possible twist, changes of lift and the SU(2) sign test. [so3_verify.py](so3_verify.py) evaluates the inequalities in section 6 using 45-digit interval arithmetic. Compare with [the saved intervals](so3_intervals.txt). These checks cover finite identities and arithmetic. They cannot establish the analytic estimates.

To rebuild the [PDF](Center-Flux.pdf) from [source](Center-Flux.tex), install Lato and run `xelatex Center-Flux.tex` twice. Section numbers in this file match the PDF page numbers.

## Audit questions

1. Do the inverse link formulas in section 2 preserve Haar measure and give the stated bound on the squared differential, including the vertex gauge variables? Check that the twist enters only the final **bridge** increment.
2. Does the corner-shortening argument in section 3 cover cut-locus endpoints and repeated eigenvalues? Are the minimizing logarithms connected?
3. In section 4, can every constant in the ball comparison and conditional score bound be chosen uniformly in the bridge endpoints and split ratio? Check the direction of the Poincaré comparison and the cost of each bisection.
4. In section 5, does the mixture identity apply to both the variance and Dirichlet form of lifted quotient observables? Check the phase cancellation, neighboring-sector overlap and coefficient of the exponential independently.
5. In sections 6 and 7, distinguish probabilities averaged over twists from estimates conditional on one twist. Check the metric factors, the image sum, the variance lower bound and which constants remain uniform in rank.

For each issue, identify the earliest unsupported implication and its effect on later claims. A missing justification, a false statement and a numerical discrepancy call for different corrections.
