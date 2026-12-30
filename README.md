# Do three limits commute in 2D Yang–Mills theory?

[Research ledger](LEDGER.md) · [SU(N) proof table](SU.md#what-is-held-fixed) · [U(N) comparison](#the-six-orders-for-un) · [SU(2) experiments](spectral-gap/README.md) · [U(N) gap proof](spectral-gap/BOUND.md) · [Center flux](spectral-gap/CENTER-FLUX.md)

**The starting law and the observable matter.** On the torus, a charge-one U(N) determinant loop keeps a signal if mesh refinement or large rank comes first. Taking equilibrium first erases it. For the SU(N) normalized trace, the arguments here give a common value in 19 of 24 cases across four starting laws. Five cases remain unresolved.

[![Six limit orders at total heat area 8. SU(N) has six covered orders for zero-charge Gibbs and consistent tilts, three for identity links and four for charge one. For U(N) the charge-one imaginary determinant gives zero with equilibrium first and 0.47237 otherwise.](limit-atlas.png)](LEDGER.md)

**Read the chart** from left to right. For example, MSR takes mesh refinement first, then equilibrium, then large rank. A question mark means the argument leaves that order open. [See the five open cases](LEDGER.md#five-open-cases).

These research notes specify the stochastic dynamics, cutoff, observable and initial law in each experiment. The arguments below are deductions from the sources linked in the proofs. They have not been peer reviewed.

## SU(N) torus with normalized fundamental Wilson loops

[**Six-order table and proof**](SU.md) · [Continuum dynamics](SU-DYNAMICS.md) · [Charge-one defect](SU-DEFECT.md)

For a quarter-area square, all six orders give $e^{-\tau/8}$ from the charge-zero conditional Gibbs law and from consistent bounded density tilts on dyadic grids. At $\tau=8$ this gives **0.36787944**. For example, a tilt by the real part of the measured loop changes the $SU(2)$ starting mean from 0.48551 to 0.51657.

The starting law matters. For identity links this analysis covers three orders. For the old lattice charge-one start it covers four orders for $N\ge3$. The latter event becomes exponentially rare on $SU(N)$. The [proof table](SU.md#what-is-held-fixed) identifies the unresolved cases.

## The six orders for U(N)

Each column gives an **expected** Wilson observable for $U(N)$. Read each row from left to right, taking the first limit first. Rank means $N\to\infty$, refinement means $m\to\infty$ at fixed physical area, and equilibrium means stochastic time $s\to\infty$. The coupling $\lambda$ stays fixed in the metric $`N\,\mathrm{Tr}(X^*Y)`$.

| First → second → last | Rectangle, once | Rectangle, twice | Torus, initial charge 1 |
|---|---:|---:|---:|
| Equilibrium → refinement → rank | $e^{-T/2}$ | $(1-T)e^{-T}$ | $0$ |
| Equilibrium → rank → refinement | $e^{-T/2}$ | $(1-T)e^{-T}$ | $0$ |
| Refinement → equilibrium → rank | $e^{-T/2}$ | $(1-T)e^{-T}$ | $e^{-3\tau/32}$ |
| Refinement → rank → equilibrium | $e^{-T/2}$ | $(1-T)e^{-T}$ | $e^{-3\tau/32}$ |
| Rank → equilibrium → refinement | $e^{-T/2}$ | $(1-T)e^{-T}$ | $e^{-3\tau/32}$ |
| Rank → refinement → equilibrium | $e^{-T/2}$ | $(1-T)e^{-T}$ | $e^{-3\tau/32}$ |

$T$ is $\lambda$ times the enclosed rectangular area. $\tau$ is $\lambda$ times the **total** torus area. The torus loop encloses one quarter of that area.

## Why the answer changes

[**Rectangle proof**](AXIAL.md) · Start at the zero field and run the gradient Langevin equation after complete axial gauge fixing. The observable is the normalized trace of the boundary holonomy or its square. A spectral covariance estimate controls relaxation uniformly in the cutoff. Wick expansion controls rank and refinement together for fixed products of rectilinear loop traces. For two windings the continuum equilibrium answer still depends on rank,

```math
e^{-T}\big[\cosh(T/N)-N\sinh(T/N)\big].
```

[**Torus proof**](TORUS.md) · Start local heat-kernel link Langevin dynamics in the lattice Gibbs law conditioned on charge one. Then allow the process to move freely. Measure the imaginary part of the determinant of a quarter-area loop. At fixed mesh and rank, equilibrium averages over fluxes, giving zero by symmetry. At fixed time, refinement or large rank makes it unlikely for a plaquette eigenvalue to approach the branch cut where the charge changes. The conditional loop expectation persists. At $\tau=8$ the two answers are **0 and 0.47236655**.

[**Uniform estimates**](UNIFORM.md) · This is the step needed for taking rank first. A character bound controls the cost of conditioning on the flux, and a short-time matrix Brownian motion estimate controls large eigenangles. The torus proof also gives a variant starting at charge zero.

## How fast do Wilson loops relax?

[**SU(2) experiments**](spectral-gap/README.md) · In 468 chains on three grids, we measured the equilibrium autocovariance of the normalized trace. On the 8 × 8 grid, the estimated decay rate falls from 9.27 to 4.09 over the first five strip pairs. The later data do not identify a spectral gap. [Print the strips](spectral-gap/Wilson-Strips.pdf) to measure the ratios by weight.

[**U(N) spectral gap proof**](spectral-gap/BOUND.md) · A determinant flux test function gives an upper bound of $`2.27\times10^{-12}`$ on the 8 × 8 grid at heat area 8, uniformly in rank. A second estimate shows that the gap tends to zero with rank on sufficiently fine fixed grids. Both estimates concern the fixed-speed Langevin generator. The determinant test is constant on SU(N).

[**SU(N) and PSU(N) proofs for review**](spectral-gap/CENTER-FLUX.md) · At fixed rank and heat area, the proposed SU(N) lower bound rules out exponential decay of the gap in the number of faces, even with a fixed central twist. For PSU(N) with all ’t Hooft flux sectors included, the proposed upper and lower bounds give the same leading exponential rate. [Audit questions](spectral-gap/CENTER-FLUX.md#audit-questions) · [Seven-page PDF](spectral-gap/Center-Flux.pdf)

## What the comparison establishes

The two U(N) examples disprove a blanket claim of commutation. They change several features simultaneously. In particular the torus uses the determinant representation, which is trivial on $SU(N)$. Within the torus example the initial law, generator and observable are identical across all six orders.

The proofs leave open the corresponding general question for a gauge-covariant stochastic quantization in a fixed bundle with a flat start and fundamental Wilson loops. They do not establish a four-dimensional result or reflection positivity at finite stochastic time. Neither temporal mixing nor reversibility alone establishes Euclidean reflection positivity.

## A separate Hamiltonian question in 2+1 dimensions

[**Fully pinned SU(2) gap**](pinned-gap/README.md) · [Proof](pinned-gap/Pinned-Gap.pdf) · [Audit equation (4)](pinned-gap/AUDIT.md) · [Lean certificate](pinned-gap/GapFloor.lean)

For the fully pinned Hamiltonian in Yu Tong’s Theorem 2, the new argument gives a gap above **1.92** for sufficiently small $x$, uniformly over even $N\ge4$ at each sufficiently large fixed dyadic pitch. It derives uniform heat-trace matching from the manuscript’s multiscale estimates. The physical argument is open to review. Lean checks the scalar deductions. The five open stochastic limit orders above remain open.

## Reproduce the checks

Python 3.10 or later suffices for the deterministic calculations and tests. NumPy is optional for sampling. [Regenerating the atlas](LEDGER.md#rebuild-the-figures) requires Matplotlib. The [spectral gap checks and simulation](spectral-gap/README.md#reproduce) have separate dependencies.

```sh
python -m unittest -v
python su_checks.py
python check_limits.py
python check_limits.py --sample
```

The [SU(N) checks](su_checks.py) use finite-rank character sums with an explicit truncation bound. See [SU(N) output](su-results.txt) and the [independent tests](test_su.py).

The [U(N) reference output](results.txt) was generated with Python 3.12.16 and NumPy 2.3.5. The [script](check_limits.py) evaluates the finite-cutoff Gaussian matrix formulas using Hermite polynomials. The optional sampler draws independent GUE matrix products and real Gaussian bridges using seed 42017. It checks the conditional bridge formula, without simulating transitions between flux sectors. The [tests](test_limits.py) include an explicit periodic charge-one configuration, a Poisson summation check and a rank-two determinant identity. The analytic estimates establish the orders of limits.
