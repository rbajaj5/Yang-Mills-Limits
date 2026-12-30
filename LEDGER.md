# Research ledger · Three limits on the torus

[Overview](README.md) · [Proof table](SU.md#what-is-held-fixed) · [Five open cases](#five-open-cases) · [Finite-rank checks](#finite-rank-checks) · [Relaxation](#relaxation) · [Atlas data](plot-data.json)

**30 December 2026.** This ledger records the scope of the arguments in these notes. They are open for review. The calculations below check finite-rank inputs.

## Reading the six orders

Take a square enclosing a quarter of the unit torus. Fix the total heat area $\tau>0$. Read each code from left to right, starting with the innermost limit. **S** sends stochastic time to infinity, **M** refines the mesh, and **R** sends the rank to infinity.

[![At total heat area 8 the normalized SU(N) trace gives 0.36788 in 19 cases. Five are unresolved. The charge-one U(N) imaginary determinant splits between 0 and 0.47237.](limit-atlas.png)](SU.md#what-is-held-fixed)

For the **SU(N) normalized fundamental trace**, every order covered in the [table](SU.md#what-is-held-fixed) gives the expectation $e^{-\tau/8}$. Each row changes only the initial law. After initialization the links evolve freely at the same speed.

| Initial law | Covered orders | Where the argument enters |
|---|---|---|
| Gibbs conditioned on zero charge | All six | The [probability of nonzero charge](SU.md#2-why-the-charge-zero-start-commutes) vanishes as the grid becomes fine. |
| Consistent bounded tilt on dyadic grids | All six | [Concentration](SU.md#3-a-nonstationary-family-that-changes-the-measured-loop) controls rank. [Fixed-rank dynamics](SU-DYNAMICS.md#consistent-tilts) supply the mesh limit. |
| All links equal to the identity on dyadic grids | SMR, SRM, MSR | [Continuum evolution from the zero connection](SU-DYNAMICS.md#flat-start) gives MSR in addition to finite-grid mixing. |
| Gibbs conditioned on lattice charge one, $N\ge3$ | SMR, SRM, RSM, RMS | [Three modified faces](SU-DEFECT.md#1-a-change-of-variables-on-three-faces) give an entropy bound sufficient for [rank first](SU-DEFECT.md#3-which-orders-follow). |

Zero charge still allows random links. Setting every link to the identity removes that randomness. At each rank, a consistent tilt uses the same bounded continuous density on fixed coarse loops at each dyadic refinement, with the uniform $L^2$ control in the proof.

## Five open cases

| Start | Orders still open here | What is missing |
|---|---|---|
| Identity links | MRS | After refinement, the finite-time continuum expectation still needs a large-rank limit and the subsequent long-time value. |
| Identity links | RSM, RMS | The [flat-start argument](SU-DYNAMICS.md#flat-start) works at fixed rank. The [entropy estimate](SU.md#4-an-entropy-bound-for-a-disk-loop) gives no bound for the initial point mass. |
| Lattice charge one | MSR, MRS | [The upper bound on the error](SU-DEFECT.md#3-which-orders-follow) scales as $m/\sqrt{N}$ at fixed rank. It leaves the finite-time mesh limit unresolved. |

These gaps leave open both existence and agreement. The SU(N) charge-one preparation is a rare lattice defect. Its interpretation differs from the U(N) determinant flux.

## Where order changes the answer

For **U(N)** take the imaginary part of the determinant of the quarter-area holonomy. Condition the initial Gibbs law on charge one. [Equilibrium first](TORUS.md#2-equilibrate-before-refining) gives zero by symmetry. [Mesh or rank first](TORUS.md#4-why-fixed-time-preserves-the-initial-condition-in-the-limit) freezes the charge at every fixed time, giving [a surviving mean](TORUS.md#5-evaluate-the-surviving-signal) of $e^{-3\tau/32}$. This is an actual disagreement. On SU(N) the determinant is identically one.

For comparison, the [U(N) rectangle in axial gauge](AXIAL.md#5-why-all-six-orders-exist) gives the same answer in every order for each fixed winding. The [comparison table](README.md#the-six-orders-for-un) uses the heat area enclosed by the rectangle.

## Finite-rank checks

[![Initial means of the real normalized trace at ranks 2, 3, 4, 6 and 8, with the analytic target shown separately.](finite-rank.png)](su-results.txt)

The [specific tilt](SU.md#3-a-nonstationary-family-that-changes-the-measured-loop) raises the initial real mean by one quarter of its Gibbs variance. At $\tau=8$ the increase is about 0.03106 for SU(2) and 0.00170 for SU(8). Each point comes from a [character sum](SU.md#6-reproducing-the-finite-rank-checks) at outer height 14. The [tail bounds](su-results.txt) apply to raw moments and exclude floating-point roundoff. The lines connect sampled ranks. This figure uses static sums. The time-dependent measurements appear below.

The [U(N) checks](results.txt) include independent bridge sampling at fixed lifted charge. The [proof of freezing](TORUS.md#4-why-fixed-time-preserves-the-initial-condition-in-the-limit) uses the diffusion estimate and [uniform bounds](UNIFORM.md).

## Relaxation

| Question | Evidence | Scope |
|---|---|---|
| How fast does the SU(2) trace decorrelate? | [468 simulated chains](spectral-gap/runs/) and [rate estimates](spectral-gap/README.md) | Early decay is resolved. No limiting plateau is identified. |
| Can strip ratios detect a frozen mode? | [Gaussian calibration](spectral-gap/README.md#gaussian-calibration) and [values](spectral-gap/controls.txt) | In a mixture of permanently frozen sectors the rate tends to zero. |
| How small can the U(N) Langevin gap be? | [Variational proof](spectral-gap/BOUND.md) and [interval calculations](spectral-gap/bounds.txt) | At heat area 8 the uniform upper bound is 2.27 × 10⁻¹² on the 8 × 8 grid. [Section 5](spectral-gap/BOUND.md#5-rank-growth-at-fixed-fine-mesh) treats growth in rank. |
| How small can the gap be for SU(N) with one fixed twist? | [Proposed lower bound by bridge bisection](spectral-gap/CENTER-FLUX.md#4-from-midpoint-estimates-to-the-gap) | At fixed rank and heat area, the bound excludes exponential decay in the number of faces. It allows slower decay. |
| What changes when PSU(N) includes all ’t Hooft flux sectors? | [Proposed exponent from the flux test and overlap](spectral-gap/CENTER-FLUX.md#5-the-cost-of-changing-the-flux) and [SO(3) intervals](spectral-gap/so3_intervals.txt) | The leading exponent is at fixed rank. For SO(3) at heat area 8 the 8 × 8 upper bound is 1.92 × 10⁻¹¹. |

These statements concern stochastic time. The determinant observable is trivial on SU(N), so the U(N) determinant argument supplies no upper bound for the SU(2) trace experiment. The five open cases above remain open.

## Finite-volume Hamiltonian in 2+1 dimensions

[Fully pinned SU(2) gap](pinned-gap/README.md) · [Analytic proof for review](pinned-gap/Pinned-Gap.pdf) · [Dependencies and audit questions](pinned-gap/AUDIT.md)

Equation (4) now follows from a four-trace comparison and a uniform bound on refinement losses. The resulting lower bound exceeds 1.92 at full pinning for sufficiently small $x$, uniformly in even $N\ge4$ for each sufficiently large dyadic pitch. The cutoff in $x$ is unknown. The [Lean checks](pinned-gap/lean-check.txt) cover the scalar comparison, refinement and numerical certificate. The application to the physical operator relies on Yu Tong’s cited estimates. This entry does not change any of the stochastic limits above.

## Rebuild the figures

The [renderer](plot_atlas.py) adapts the palette, source checks and reproducible figures from Ravi Bajaj’s [Hodge Lab idea atlas](https://github.com/rbajaj5/hodge-lab/blob/3747ea89b233a83f7298fe6e1b0501ec744af58b/experiments/plot_idea_atlas.py). All mathematical inputs come from this repository.

```sh
python -m pip install matplotlib==3.10.8
python plot_atlas.py
python -m unittest -v
```

Use `python plot_atlas.py --svg` for vector copies. The script reads the proof tables, recomputes the five finite-rank rows and checks the determinant signal. [Plot data](plot-data.json) records the values and file hashes. The tests check agreement between the sources, data and checked-in images. They leave the analytic arguments for mathematical review.
