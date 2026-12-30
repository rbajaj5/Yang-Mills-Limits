# Two heat traces and the fully pinned SU(2) gap

[Six-page note](Pinned-Gap.pdf) · [LaTeX](Pinned-Gap.tex) · [Lean proofs](PinnedGap.lean) · [Numerical checks](checks.txt) · [Research ledger](../LEDGER.md)

The lower bound for the fully pinned, small-$x$ comparison improves from **0.0169060 to 0.0366848** in the scaled Hamiltonian units. The factor of 2.17 measures the improvement in the bound. The actual interacting gap is unknown here.

The starting point is **Yu Tong**, [*A Uniform Finite-Volume Spectral Gap for SU(2) Yang–Mills Theory in 2+1 Dimensions*](https://github.com/YuTong94/KogutSusskindGroundState/blob/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe/paper/UniformGap.tex), [revision `08d81ac`](https://github.com/YuTong94/KogutSusskindGroundState/tree/08d81acd5a5eb67d0310e6a6b9bacd51d1d09efe). This directory contains an independent derivation and implementation. It uses the fully pinned step in the proof of Theorem 2. The calculation is separate from the 2D stochastic limits elsewhere in this repository.

## Keeping the first excited weight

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
| Harmonic calculation, pp. 3–6 | The limiting harmonic value is about 1.92037775. A physical lower bound of 1.92 is **conditional** on the analytic inputs, especially uniform matching at every fixed enlarged time in equation (4). |

The proofs take the physical comparisons as hypotheses. They give no new conclusion for the unpinned Hamiltonian, infinite volume or four-dimensional Yang–Mills theory.

## Reproduce

Run these commands from the repository root with Python 3 and NumPy installed. The [recorded output](checks.txt) used Python 3.12.16 and NumPy 2.3.5.

```sh
cd pinned-gap
python3 check_gap_bounds.py
OPENBLAS_NUM_THREADS=1 python3 check_pinned_modes.py
```

[Exact checks](check_gap_bounds.py) cover 5,004 rational spectra, 1,003 compact-comparison inputs and a rational enclosure of the limiting harmonic root. [Mode checks](check_pinned_modes.py) compare projected matrices against the secular equation and sample larger meshes. These calculations only evaluate the harmonic model and the comparison formulas.

From the same directory, with Lean managed by Elan, use the [pinned Mathlib revision](lakefile.toml) and [toolchain](lean-toolchain).

```sh
lake update
lake exe cache get
lake env lean -j 1 -DmaxHeartbeats=800000 -DwarningAsError=true PinnedGap.lean
```

The [recorded Lean check](lean-check.txt) used Lean 4.33.0-rc1 with Mathlib at `6c5a9081e9b704f0d366214e1fd5e68e1538a4b2`. Each of the three proofs reports only the standard axioms `propext`, `Classical.choice` and `Quot.sound`. No checkout of Yu Tong’s repository is needed.
