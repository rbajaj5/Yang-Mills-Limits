# Audit of equation (4) and the 1.92 bound

[Full proof in LaTeX](Pinned-Gap.tex) · [PDF, pp. 7–10](Pinned-Gap.pdf#page=7) · [Lean certificate](GapFloor.lean) · [Exact checks](check_gap_bounds.py)

**Claim for review.** For each sufficiently large fixed dyadic $m$ there exists $x_0(m)>0$ such that, simultaneously for all even $N\ge4$ and $0<x\le x_0(m)$, the gauge-invariant gap of $\mathcal L_{x,1}=xH_{N,x}+P_N/x$ exceeds $48/25$. The energy unit is the inverse side length. This is a deduction from [Yu Tong’s manuscript](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex), pinned to revision [08d81ac](https://github.com/YuTong94/KogutSusskindGroundState/tree/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe). Its cited multiscale results remain external dependencies. The proof supplies no numerical threshold for $x$.

## The question to audit first

Do the estimates at the manuscript’s rounded time near 40 extend uniformly to **both strengths at both times**, when the time is in a fixed compact interval? A statement just at the original rounded time would not imply that extension. The argument uses the estimates inside the proof, before that time is fixed numerically.

Use $R=\log(1/x)$ and $N\ge m^2R^2$. Fix $H>40$ independently of $N,x$. For every multiple $\ell$ of 32 with $40\le t=\ell\delta\le H$ and $\delta=cb/x$, take $k=1,2$ and $\alpha=1/2,1$. Let $L_{k,j}(\alpha)$ be the log of the sampled physical trace at duration $kt$ with $2^jk\ell$ insertions of strength $\alpha$ and step $\delta/2^j$. The oscillator trace $Z_{G_\delta,\alpha}$ uses the **original** mesh throughout.

| Dependency in Yu Tong’s source | Application in the proof |
|---|---|
| [Shrinking boxes](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L846-L892) and [regular histories](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L919-L963) | Use periods $x,x,ktx$, fixed ratios $[1/2,2H+1]$. Enlargement changes constants and the smallness threshold. The pin and $m,c$ stay fixed. |
| [Spatial counts and mesh](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4454-L4512) | $c/(mR^2)<\delta\le c/R^2$. The final count of spacetime sites stays $O_{m,c,H}(R^6)$. All required counts are multiples of 32. |
| [Relative cut error](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4514-L4582) and [Haar coordinates](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4584-L4669) | A failure costs at least $\delta x^{-1/50}$ even at half strength. The comparison with the bare trace costs at most $\exp(CR^7)$. |
| [Quadratic error and Gaussian tail](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4701-L4807) | The pin remainder uses $k\ell\delta\le2H$ and the covariance bound uses $\alpha\ge1/2$. Neither requires $k=2$ when $\alpha=1/2$. |
| [Time-cover Hessian](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4973-L5015), [determinants](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L5096-L5156) and [fixed-closure identity](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L5208-L5291) | Sum exponentially small errors over scales in reverse order. All extensive terms are linear in duration, with no dependence on strength or twist. |
| [Energy and trace caps](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L5309-L5451) | $E_\delta(1)-E_\delta(1/2)\le3+48m$. Symmetric powers in the determinant count invariant oscillator states after Haar averaging. |
| [Gradient bound](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L5453-L5527) and [dyadic refinement](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L5529-L5635) | Apply the same refinement inequality twice, once at each duration. The marked bare marginal is independent of refinement. |
| [Original short-time cap](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L5640-L5669) | $Q_{\rm phys}(41)\le3/2$ by monotonicity. This step uses only the original fixed-time comparison. |
| [Physical frequencies](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4085-L4162) and [localization](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex#L4339-L4433) | Project to color invariants before the inner min–max argument. There is no color-invariant excitation of degree one. |

## Direct proof of matching

The source compares three traces. To add $(k,\alpha)=(1,1/2)$, use the first five rows above. The domain restrictions are identical and the same estimates apply to all four. In particular, for constants $C,a>0$ depending only on $m,c,H$, the log error in the sampled comparison is bounded by a constant times

```math
R^C e^{-47R/100}
+R^6\exp(-a e^{R/100}/R^{14})
+e^{CR^7}\left(R^6e^{-a b^{-1/50}}+e^{-\delta e^{R/50}}\right)
+e^{-a R^2}.
```

Here the last term is a sum bound over **all** reduction depths. The number of two-layer time cells at the step ending at $r'$ is $t x/(2cr')\ge (20/c)R^2m^i$ at backward index $i$. The determinant block dimension is at most a constant times the square of this count. The exponential Fourier tail absorbs the resulting cubic prefactor. All four errors are $o(R^{-p})$ for every fixed $p>0$.

Writing $\varepsilon_R$ for a uniform bound, the log of the physical trace at mesh $\delta$ obeys

```math
\left|L_{k,0}(\alpha)-ktA-\log Z_{G_\delta,\alpha}(kt)\right|\le\varepsilon_R.
```

The formula for $A$ on page 8 subtracts the two Gaussian normalization terms from the Haar term, then divides by $t$. The term containing the mean log determinant is computed on the infinite time cover. Each summand is linear in $\ell$ before this division. This explains why a common $A$ works even though no uniform bound on its size is required.

At each duration $\beta=kt$ put $d_j=L_{k,0}(1)-L_{k,j}(1)$. While $d_j\le1$, convexity in the strength and monotonicity under mesh halving give

```math
\frac{\beta}{2}\mathbb E_j P
\le L_{k,0}(1/2)-L_{k,0}(1)+d_j
\le\beta(3+48m)+2\log(11/10)+2\varepsilon_R+1.
```

Here $P=P_N/x$. The slope cancels between the strengths at the **same duration**. The bad-slice contribution in the gradient estimate is at most $Cx^{-1}\exp(CR^7+1-a b^{-1/50})=o(1)$. Only one marked observation is used, so there is no growing factor $2^j$. Hence $\mathbb E_j[x|\nabla P|^2]\le C$ and $0\le d_{j+1}-d_j\le B4^{-j}$ with $B=C\delta^2$ common to both periods.

Choose $x$ small enough that $4B/3\le1$. Induction gives $0\le d_j\le(4B/3)(1-4^{-j})$. Take the limit at each fixed lattice using the source’s trace convergence. Since the bound just proved is independent of $j,N$, the resulting limits obey the same bound uniformly in $N$.

Thus the continuous matching error in (4) is at most $\varepsilon_R+4B/3$. In the difference of the two log ratios the losses enter as $-2d_\infty(t)+d_\infty(2t)$. The bound on the absolute defect difference is **$3\varepsilon_R+8B/3=O_{m,c,H}(R^{-4})$**. Choosing $H=T+1$ gives the claimed regime at every fixed $T\ge80$. There is no claim of a rate uniform in $T$.

## An independent check on the use of enlarged periods

The qualitative conclusion in (4) can also be obtained using only the long traces for $40\le\ell\delta\le41$. This still needs the estimates for every admissible count in that window. It uses neither the fourth pair nor a large period ratio. It gives no explicit rate outside the window.

Let $Q_p,Q_g$ be the physical and sampled oscillator traces shifted by their own ground energies $E_p,E_g$. They are holomorphic for $\Re z>41$ by absolute convergence and bounded in modulus by $3/2$, since $|Q(z)|\le Q(\Re z)$. The oscillator continuation follows by the nonnegative invariant multiplicities in the Mehler expansion. For $u=2\ell\delta$ in $(80,82)$ the long-circle argument gives

```math
\log Q_p(u)-\log Q_g(u)=u C_{N,x}+o(1), \qquad C_{N,x}=A+E_p-E_g.
```

Crucially $C_{N,x}$ is independent of $\ell$. The caps and $Q_p,Q_g\ge1$ on the positive real axis bound this constant by evaluating at one admissible point. Along any sequence $x\downarrow0$ and allowed $N$, extract a subsequence with $C_{N,x}\to c_0$ and both traces converging locally uniformly on this half-plane by Montel’s theorem. Call the limits $F,G$.

For each $v\in(80,82)$ choose $\ell=32\lceil v/(64\delta)\rceil$. Then $2\ell\delta\to v$ within the window. Local uniform convergence gives $F(v)=e^{c_0v}G(v)$. By the identity theorem this holds throughout the half-plane. Along the whole real ray $v>41$, both limits lie in $[1,3/2]$. Hence $c_0=0$ and $F=G$. Every subsequence has this property, so a sequence violating uniform convergence on a fixed compact interval is impossible. Undoing the ground shifts recovers (4) with the same $A$ and error $o(1)$.

## Verifying the final inequality

1. The first physical oscillator excitation costs two quanta. An adjoint triplet has no invariant linear polynomial. The centered squared radius in any lowest triplet is invariant and has excitation energy $2\lambda_\delta$.
2. The Fourier calculation on pages 5 and 10 yields $\mu^2\ge2700/2929>(9601/10000)^2$ for every admissible row law. The rational calculation avoids assuming which lattice minimizes the frequency.
3. In the small-count range the invariant localization error is at most $C_m m^{30}R^{30}e^{-R/4}$. In the large-count range the inverse-operator estimate gives $|2\lambda_\delta-2\mu|\le C_m\delta^2$. Neither step expands the large frequencies in powers of $\delta W_0$.
4. Fix $T=10^6$ and take $x$ sufficiently small to make each applicable frequency or localization error at most $10^{-4}$ and the log-defect discrepancy at most $e^{-2(T+1)}/4$. This is an existence argument with a very small positive tolerance. No physical computation of the cutoff has been made.
5. At $T\le t\le T+1$, the loss in the lower gap estimate is at most $84/10^6$. Thus $\Delta>1.9202-0.0001-0.000084=1.920016$. The small counts have a larger margin.

### What to challenge

A counterexample to any cited uniform multiscale estimate would affect this deduction. In the local argument, check the common slope before Haar integration, the use of the one-slice bound under arbitrary refinement, the exclusion of the degree-one states and the order of the two limits. The claim is strictly about **full pinning** in a shrinking box. It does not pass through removal of the pin.

[Refinement.lean](Refinement.lean) verifies the geometric induction and signed error bound. [GapFloor.lean](GapFloor.lean) links them to the spectral comparison in [PinnedGap.lean](PinnedGap.lean). The declaration *floor_from_samples* lists its inputs explicitly. Its sample sequences are shifted by $\beta E_p$, so its slope is $A+E_p-E_g$. Lean does not construct the Hamiltonian or prove the physical inputs. [Recorded Lean output](lean-check.txt) · [Numerical and exact checks](checks.txt)
