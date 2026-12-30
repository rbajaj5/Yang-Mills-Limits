# Two heat traces and the fully pinned SU(2) gap

[Audit equation (4)](AUDIT.md) · [Ten-page proof](Pinned-Gap.pdf) · [LaTeX](Pinned-Gap.tex) · [Lean certificate](GapFloor.lean) · [Research ledger](../LEDGER.md)

**Result for review.** For each sufficiently large fixed dyadic pitch $m$, there exists $x_0(m)>0$ such that the fully pinned, gauge-invariant Hamiltonian satisfies

```math
\operatorname{gap}\!\left(x H_{N,x}+P_N/x\right)>1.92
\quad (0<x\le x_0(m),\quad N\ge4\text{ even}).
```

This is a small-box lower bound in inverse side-length units. The threshold $x_0(m)$ is unspecified. The proof derives the previously conditional matching step from the cited multiscale estimates. The analytic deduction is open to review, and the Lean files check the scalar steps.

The starting point is **Yu Tong**, [*A Uniform Finite-Volume Spectral Gap for SU(2) Yang–Mills Theory in 2+1 Dimensions*](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex), [revision `08d81ac`](https://github.com/YuTong94/KogutSusskindGroundState/tree/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe). This directory contains an independent derivation and implementation. It uses the fully pinned step in the proof of Theorem 2. The calculation is separate from the 2D stochastic limits elsewhere in this repository.

## How the matching argument works

With $R=\log(1/x)$ and $N\ge m^2 R^2$, fix an observation time $T\ge80$ before taking $x$ small. At the rounded mesh time $t\in[T,T+1]$ the [proof on pages 7–9](Pinned-Gap.pdf#page=7) gives, for $k=1,2$,

```math
\log Z(kt)-ktA-\log Z_{G_\delta}(kt)=O_{m,c,T}(R^{-4}).
```

The constant is uniform in the lattice size. The same normalization $A$ works for both periods. The key extra comparison uses half strength on the shorter circle. It controls the accumulated loss as its observation mesh is repeatedly halved. The two periods can then be compared at full strength in continuous time.

The physical oscillator has no invariant degree-one states. Its first excitation costs two quanta. [Page 10](Pinned-Gap.pdf#page=10) uses a rational lower bound for the lowest frequency and one fixed time to reach 1.92. The argument does not need a numerical estimate of an exponentially small defect. The separate limit and harmonic minimizer calculations appear on pages 3–6.

## A weaker bound at fixed tolerance

Let $Z(t)$ be the heat trace, $Q(t)=e^{tE_0}Z(t)$ its ground-shifted version, and $r=e^{-t(E_1-E_0)}$. Each weight after the ground state is at most $r$. Squaring the weights gives $Q(2t)\le 1+r(Q(t)-1)$, so

```math
\frac{Z(t)^2}{Z(2t)}
\ge \frac{Q(t)^2}{1+r(Q(t)-1)}
\ge \frac{(1+r)^2}{1+r^2}.
```

The last inequality is sharp for two levels. Under the [heat-trace comparison hypotheses](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/KSVacuum/HeatTrace.lean), the common energy shift cancels. The reference cap $Q_G(t)\le 11/10$ and one-sided log errors $2e+d\le 3/20$ bound the ratio above by $121/85$. This forces $r\le 2/9$. For $0<t\le 41$ we obtain

```math
\Delta\ge \frac{\log(9/2)}{41}=0.0366848146\ldots
\qquad\text{versus}\qquad
\frac{\log 2}{41}=0.0169060288\ldots
```

Section 13 of the manuscript uses a different error budget. Page 1 of the note tightens its long-trace refinement tolerance from $1/20$ to $1/40$. This may shrink the admissible range of $x$. The threshold remains unspecified.

## What is verified

| Result | Scope |
|---|---|
| `Excitations.comparison_floor` | Lean proves the lower bound from the shifted-trace hypotheses. |
| `Transfer.compact_rate` | Lean improves the scalar compact-interval estimate given the two tests and overlap bounds for a balanced pair. The comparison constant is an input. |
| `Excitations.gap_window` | Lean controls the gap from both sides when two spectra have sufficiently close log-trace ratios and satisfy an earlier trace cap. |
| [Refinement](Refinement.lean) | Lean bounds the total dyadic loss and the signed defect error given the one-step estimates and convergence at each fixed lattice. |
| [Gap floor](GapFloor.lean) | Lean derives the strict $48/25$ bound from the listed sampled comparisons, refinement, spectral and Fourier inputs. See `floor_from_samples`. |
| [Physical comparison](AUDIT.md) | The analytic argument derives (4) and applies it to the Hamiltonian. The guide lists the external results used and a second proof of qualitative matching. |

The Lean modules do not formalize the full physical theory. These results give no new conclusion for the unpinned Hamiltonian, infinite volume or four-dimensional Yang–Mills theory.

## Reproduce

Run these commands from the repository root with Python 3 and NumPy installed. The [recorded output](checks.txt) used Python 3.12.16 and NumPy 2.3.5.

```sh
cd pinned-gap
python3 check_gap_bounds.py
OPENBLAS_NUM_THREADS=1 python3 check_pinned_modes.py
```

[Exact checks](check_gap_bounds.py) cover 5,004 rational spectra, 1,003 compact-comparison inputs and a rational enclosure of the limiting harmonic root. They also test the inverse moments of 66 cycle Laplacians, the signed refinement errors and the final rational margin. [Mode checks](check_pinned_modes.py) compare projected matrices against the secular equation and sample larger meshes. These calculations only evaluate the harmonic model and the comparison formulas.

From the same directory, with Lean managed by Elan, use the [pinned Mathlib revision](lakefile.toml) and [toolchain](lean-toolchain).

```sh
lake update
lake exe cache get
lake build
```

The [recorded Lean check](lean-check.txt) used Lean 4.33.0-rc1 with Mathlib at `6c5a9081e9b704f0d366214e1fd5e68e1538a4b2`. The three files were compiled in order with the pinned dependencies available locally. Each printed declaration reports only the standard axioms `propext`, `Classical.choice` and `Quot.sound`. No checkout of Yu Tong’s repository is needed.
