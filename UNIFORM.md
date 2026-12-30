# Uniform control of plaquette angles

[Return to the torus proof](TORUS.md)

This appendix supplies two bounds for the **same** torus experiment as in [the main proof](TORUS.md). For fixed $\tau>0$, uniformly in $N$ and all sufficiently fine even grids,

1. the lifted integer $k$ has $\Pr(k=1)\ge c_\tau>0$,
2. except on an event of probability at most $C_\tau M\exp(-NM/(128\tau))$, every face has all eigenangles in $(-\pi/3,\pi/3)$ and its traced principal angle equals its lifted real increment $x_f$.

The estimates are for $M=m^2$ faces. The threshold for $m$ can depend on $\tau$. In particular these bounds apply when taking rank first on the entire tail of the mesh sequence.

## 1. Partition bounds and the mass of one sector

Use the highest weights and Casimirs in [Lemoine, equations (2), (3), (5)](https://arxiv.org/pdf/1911.07010#page=2). Label an $SU(N)$ representation by $\alpha_1\ge\dots\ge\alpha_N=0$, put $d_j=\alpha_j-\alpha_{j+1}$ and $H_\alpha=\sum_{j=1}^{N-1}\min(j,N-j)d_j$. Here $|\alpha|=\sum_i\alpha_i=\sum_j j d_j$. Its Casimir satisfies

```math
c'(\alpha)=\frac1N\left(\sum_i\alpha_i^2-\frac{|\alpha|^2}{N}
+\sum_{j=1}^{N-1}j(N-j)d_j\right)\ge H_\alpha/2 .
```

Consequently for any $u>0$,

```math
\sum_\alpha e^{-u H_\alpha}
\le \prod_{r\ge1}(1-e^{-ur})^{-2}<\infty .
```

This bound is independent of rank. Polynomial factors in $H_\alpha$ are absorbed by halving $u$. The $U(N)$ extensions have weights $\alpha+n\mathbf1$, $n\in\mathbb Z$, and Casimir $c'(\alpha)+(n+|\alpha|/N)^2$. The Gaussian sum over $n$ is uniformly bounded in the translation for $t\ge\tau/2$ in the heat factor $e^{-tc/2}$. Thus the genus-one partition function satisfies

```math
1\le Z_N(t)=\sum_{\lambda\in\widehat{U(N)}} e^{-t c(\lambda)/2}\le C_\tau
\qquad (t\ge \tau/2).
```

The character expansion and Schur orthogonality give

```math
B_N(k)=\sum_\alpha e^{-\tau c'(\alpha)/2}
\cos(2\pi k|\alpha|/N).
```

Indeed the mean of an irreducible representation matrix of a Haar commutator is $I/(\dim\alpha)^2$ by two Haar integrations. The central twist contributes its scalar phase, and conjugate representations pair. Haar commutators in $U(N)$ have the same distribution as those in $SU(N)$ since central phases cancel.

Replacing $j$ by $j-N$ when $j>N/2$ in $\sum_j j d_j$ gives a representative of $|\alpha|\bmod N$ of absolute value at most $H_\alpha$. Therefore

```math
1\le B_N(0)\le C_\tau,\qquad
0\le B_N(0)-B_N(1)\le
\frac{2\pi^2}{N^2}\sum_\alpha H_\alpha^2 e^{-\tau H_\alpha/4}
\le C'_\tau/N^2 .
```

For the finitely many smaller ranks use strict positivity of the heat kernel. Thus $\inf_N B_N(1)>0$, and $`0<B_N(k)\le B_N(0)`$. The Gaussian mixing formula in the torus proof gives the first assertion. The trivial special-unitary factor at $N=1$ has $B_1(k)=1$.

## 2. A face is dominated by a short Brownian path

Attach conditionally independent group Brownian bridges to the plaquettes, each from the identity to $P_f$ in time $\delta=\tau/M$. These are **auxiliary paths in heat-kernel time**, separate from the link Langevin evolution. Their continuous determinant angles give the cover coordinates $x_f$.

The probability of any conjugation-invariant event of one such path is its ordinary Brownian probability reweighted by the following function of its endpoint $u$.

```math
w(u)=\frac{\int_{G^2}p_{\tau-\delta}(u^{-1}[a,b])\,da\,db}{Z_N(\tau)}.
```

To obtain this identity, insert the conditional probability of the path event given the endpoint into that face kernel, then merge the other kernels as in the torus proof. The conditional probability is central, so the convolution reduction applies. Expanding the numerator gives the sum of $e^{-(\tau-\delta)c(\lambda)/2}\chi_\lambda(u^{-1})/\dim\lambda$ by the same commutator integral. Each character ratio is bounded by one in modulus. Hence $w(u)\le Z_N(\tau-\delta)/Z_N(\tau)\le C_\tau$.

## 3. Excursions of unitary Brownian motion

For ordinary group Brownian motion (see [Collins–Dahlqvist–Kemp, section 2.1](https://arxiv.org/abs/1502.06186) for the normalization) write $`dU_r=U_r\,dB_r-\frac12U_r\,dr`$ in Itô form. Here $B$ is skew-Hermitian Brownian motion in the metric $`N\,\mathrm{Tr}(X^*Y)`$. The drift follows from $\sum X_j^2=-I$ for an orthonormal Lie algebra basis. For unit complex vectors $v,w$,

```math
\sum_j|v^*U_r X_j w|^2=1/N,
```

by completeness of the same basis. Thus the real and imaginary parts of the scalar martingale obtained from the matrix martingale $`R_r=\int_0^r U_\ell\,dB_\ell`$ via $`v^* R_r w`$ each have quadratic variation at most $\delta/N$ up to time $\delta$.

For $\delta\le1$, an excursion $\sup_{r\le\delta}\Vert U_r-I\Vert_{\mathrm{op}}\ge1$ implies $\sup_{r\le\delta}\Vert R_r\Vert_{\mathrm{op}}\ge1/2$. Approximate both optimizing vectors by a $1/4$-net of the complex unit sphere of cardinality at most $9^{2N}$ by real volume comparison. The approximation loses at most half the operator norm. Some net pair therefore has scalar modulus at least $1/4$, so one real component in absolute value reaches $1/(4\sqrt2)$. The exponential martingale maximal inequality and a union bound yield

```math
\Pr\left(\sup_{r\le\delta}\Vert U_r-I\Vert_{\mathrm{op}}\ge1\right)
\le 4\cdot 9^{4N}e^{-N/(64\delta)}
\le 4 e^{-N/(128\delta)}
```

for $\delta\le 1/(512\log9)$. No independence of the different faces is needed. Apply the one-face domination and sum over faces.

On every remaining path, all eigenangles stay in $(-\pi/3,\pi/3)$ because $`|e^{i\theta}-1|<1`$. Their sum is a continuous real lift of the determinant angle starting at zero. It equals $x_f$ even if that sum exceeds $\pi$ in absolute value. This last point is why the main argument uses the trace of the principal matrix angle.
