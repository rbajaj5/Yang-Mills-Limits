# SU(2) Wilson loop correlations

[Research ledger](../LEDGER.md) · [U(N) gap proof](BOUND.md) · [Center flux](CENTER-FLUX.md) · [Printable strips](Wilson-Strips.pdf) · [Chain summaries](runs/) · [Reproduce](#reproduce)

**The SU(2) loop decorrelates quickly at first.** On an 8 × 8 grid, the effective rate falls from 9.27 to 4.09 over the first five strip pairs. Halving the time step gives 9.35 and 4.08 for the same pairs. The later intervals widen and no stable limiting rate is resolved. These data leave the [five open SU(N) cases](../LEDGER.md#five-open-cases) unchanged.

We measure half the trace of a square enclosing one quarter of the unit torus at total heat area 8. Time means stochastic time throughout. A physical Hamiltonian mass gap would require a different operator.

[![The two time steps give similar early decay rates. Error bars widen for later strip pairs.](rates.png)](strip-rates.csv)

| Strip pair | Step 1/2048, 72 chains | Step 1/4096, 36 chains |
|---|---:|---:|
| 0 / 1 | 9.27 [9.18, 9.36] | 9.35 [9.25, 9.45] |
| 1 / 2 | 6.39 [6.26, 6.52] | 6.33 [6.16, 6.49] |
| 2 / 3 | 5.19 [4.94, 5.45] | 5.23 [4.93, 5.57] |
| 3 / 4 | 4.71 [4.34, 5.09] | 4.30 [3.88, 4.79] |
| 4 / 5 | 4.09 [3.51, 4.79] | 4.08 [3.38, 4.84] |
| 5 / 6 | 3.30 [2.48, 4.38] | 3.29 [2.42, 4.53] |
| 6 / 7 | 3.62 [2.46, 5.33] | 3.06 [1.50, 5.20] |

Brackets give pointwise 95% bootstrap intervals. The [complete table](strip-rates.csv) retains the noisy tail and all 12 runs on the 4 × 4, 6 × 6 and 8 × 8 grids. See the [diagnostics](diagnostics.csv) for initialization and time-step checks.

## What gets weighed

For a centered real equilibrium observable $`F`$ and a nonnegative self-adjoint operator $`A`$ generating the semigroup $`e^{-sA}`$, the spectral theorem gives

```math
C(s)=\langle F,e^{-sA}F\rangle=\int e^{-s\lambda}\,d\rho_F(\lambda).
```

Integrate over consecutive strips of width $`h=1/8`$ and compare their areas.

```math
w_k=\int_{kh}^{(k+1)h} C(s)\,ds,\qquad
r_k=\frac{1}{h}\log\frac{w_k}{w_{k+1}}.
```

With $`z=e^{-h\lambda}`$, the weights $`w_k`$ are moments of the positive measure obtained by weighting $`d\rho_F`$ by $`(1-z)/\lambda`$ (value $`h`$ at zero) and mapping to $`z`$. Every matrix with entries $`w_{i+j}`$ is positive semidefinite. Cauchy–Schwarz gives $`w_kw_{k+2}\ge w_{k+1}^2`$, so the exact rates decrease toward the lowest spectral value seen by $`F`$. For a pure exponential they are constant. A slow mode can be invisible if its overlap with the loop is zero, or hard to detect if the overlap is small.

**To try the paper measurement**, print page 2 of [Wilson-Strips.pdf](Wilson-Strips.pdf) at 100%, check the 50 mm scale, then cut out the six outlines and weigh them in order. Take eight times the natural logarithm of each earlier mass divided by the next. Uniform paper density cancels.

The [template](print_strips.py) linearly interpolates the estimated covariance. Each strip is 150 mm wide with $`C(0)`$ represented by 102 mm, so its area in square millimeters is $`150\times102\,w_k/(h C(0))`$. On 80 g/m² stock multiply by 0.08 mg/mm². Ink and cutting uncertainty can dominate the last piece, about 14 mg. These masses were computed numerically. No physical weighing was performed.

## Reproduce

From the repository root, using Python 3.12, check the saved chain summaries, evaluate the gap inequalities, and rebuild the analysis and figures.

```sh
cd spectral-gap
python -m pip install -r requirements.txt
python verify.py
python compact_bound.py
python frozen_control.py
python analyze.py
python plot_rates.py
python print_strips.py replay.pdf
```

Compare the output with the [interval bounds](bounds.txt), [Gaussian controls](controls.txt) and [analysis log](analysis.txt). The interval checks verify the numerical inequalities in the proof. The analytic argument is open for review. For the original typography, set `STRIP_FONTS` to a folder containing `Lato-Regular.ttf` and `Lato-Bold.ttf`. The default fallback is DejaVu Sans.

To rerun the simulations from this directory, use a POSIX shell and a C++17 compiler with OpenMP. The scripts use GNU g++ and default to nine threads. They build in temporary directories and keep new summaries separate from the reference files.

```sh
sh run.sh
sh extend.sh
for f in runs/*.tsv; do
    cmp "$f" "replay/${f#runs/}" || exit 1
done
```

All 468 chains reproduced byte for byte in the original environment with GNU g++ 14.2. Different normal generators, processors and floating-point optimizations can change individual trajectories. The seeds, grid sizes and observation windows are specified in [run.sh](run.sh) and [extend.sh](extend.sh).

## SU(2) model and sampler

The [simulator](su2.cpp) uses the [SU(N) torus model](../SU.md#what-is-held-fixed). The links are unit quaternions. The metric 2 Tr(X*Y) gives each imaginary quaternion unit squared norm 4. For a face with half trace cos θ the heat kernel at δ = 8/m² is proportional to

    Σ over n≥1 of n sin(nθ) exp(−δ(n²−1)/8) / sin θ.

Poisson summation gives the equivalent image sum of (θ+2πj) exp(−2(θ+2πj)²/δ) / sin θ. The code uses j=0 and adds j=−1 above π/2, with limiting expansions near the endpoints. Neglected images are tiny at δ≤1/2. [The verifier](verify.py) compares this approximation with a high-precision character expansion at selected angles. This is a numerical check. It provides no uniform error bound. The action is the product of the face kernels with respect to product Haar measure.

The Metropolis-adjusted Langevin proposal for every link is left multiplication by exp(v), where v = dt g/4 + sqrt(dt/2) ξ, g is the derivative of the log density in the imaginary quaternion basis and ξ is standard normal in three coordinates. The entire proposal is rejected if any length reaches π. Otherwise the reverse increment is −v and the two exponential Jacobians cancel. The Hastings correction uses the difference of the forward and reverse squared Gaussian residuals divided by dt. Rejections consume a discrete time step. Each run also compares the force to finite differences on a random lattice. The largest absolute discrepancy was below 4 × 10⁻⁸. The chain targets the approximate Gibbs density. Its finite-step transition law approximates the desired continuous dynamics.

We use W = half the trace of the square holonomy. Center by the common Gibbs mean 0.4855092691277426 computed from the torus character sum. [The analysis](analyze.py) rechecks the mean and variance 0.1242502079882 by midpoint quadrature in θ with the disk and complement character factors. For the particular density tilt in [the tilt argument](../SU.md#3-a-nonstationary-family-that-changes-the-measured-loop), the real excess mean at time s equals C(s)/4. Thus the strip ratio probes that preparation. It does not simulate continuum dynamics starting at the identity or conditioning on a rare defect.

Every perimeter link contributes (1−W²)/4 to the squared gradient of W. There are 2m such links. The exact initial negative covariance slope is m(1−E W²)/2. For m=8 it is 2.56012. The one-step estimates from the 72-chain run and half-step check were 2.53834 and 2.54817. This diagnostic shows a residual time-discretization error. The two corresponding acceptance fractions were 0.98996 and 0.99645.

## Sampling and diagnostics

The ten grid and step combinations in [run.sh](run.sh) each use 36 independent chains, warm-up 12, duration 96 and sampling interval 1/64. The additional main run 8-2048-fine uses 72 chains, warm-up 16, duration 128 and sampling interval 1/128. The independent 8-4096-refine check uses 36 chains and otherwise the same observation protocol. The 12 runs contain 468 chains in all. The fine run was added after examining preliminary results to improve precision and check quadrature. All production runs are retained.

Each row in [runs/](runs/) is a tab-separated chain summary. In order, the columns give acceptance, mean W, mean squared one-step change divided by twice the step, then centered autocovariances at lags from zero through 1.5. For each lag we average over matching translated loops and all available paired times. We do not treat loops or overlapping time origins as independent. Even-numbered chains start at identity and odd-numbered chains start with independent Haar links, with indexing from zero. Only post-warm-up observations enter the estimates.

[The diagnostic table](diagnostics.csv) includes both starting groups and the pooled means. At 8-2048-fine the two group means are 0.48453 and 0.48648. The overall mean is 0.485508 with a standard error of 0.000843. The shorter 8-2048 run gave 0.48235 with standard error 0.00115, about 2.7 standard errors low. All 12 measured means and centered second moments were within four estimated standard errors of the targets. These checks cannot exclude slow equilibration.

[The rate table](strip-rates.csv) uses 10,000 whole-chain bootstrap draws stratified by initialization, with seed 9731. Each draw forms the two weights before taking their log ratio. Intervals are pointwise percentiles. If any resample has a nonpositive weight, the interval is marked nan and the fraction with both weights positive is reported. All point estimates are preserved, including noisy reversals. The report shows pairs 0–6, the common initial run of pairs with intervals available in both highlighted runs. For the main run the first empirical failure of the adjacent Hankel inequality is at k=5. No monotonicity is imposed. Halving the observation frequency on the same main run changes the first rate from 9.269 to 9.299 and the fifth from 4.089 to 4.088. Intervals exclude quadrature, model, burn-in and time-step errors.

## Gaussian calibration

Hold the flux k fixed. Face increments have mean 2πk/m², with independent Gaussian variance δ conditioned on their sum. Evolve their fluctuations by a linear Gaussian diffusion with drift −L/δ for the positive dual lattice Laplacian L and noise covariance rate 2L. Let D denote the indicator of the square and V = 3τ/16. The covariance of its centered angle sum is B(s) = δ Dᵀ exp(−sL/δ)(I−11ᵀ/m²)D. [The control script](frozen_control.py) evaluates this by a discrete Fourier transform.

The expectation of the sine at fixed flux is exp(−V/2) sin(πk/2). After conditional centering its covariance equals exp(−V) sinh B for even k and exp(−V)(cosh B−1) for odd k. The lowest nonzero frequency r = 4m² sin²(π/m)/τ has nonzero overlap with the square. The two rates are r and 2r. The globally centered mixture with flux weights proportional to exp(−2π²k²/τ) retains the variance of the sector means, so its limiting rate is zero. These are controls with permanently frozen sectors. The compact U(N) calculation in [the proof](BOUND.md) allows sectors to change.
