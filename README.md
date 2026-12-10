# HaloKeeping.jl

[![CI](https://github.com/OrbitAR7/HaloKeeping.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OrbitAR7/HaloKeeping.jl/actions/workflows/CI.yml)

Closed-loop stationkeeping on the Earth-Moon 9:2 near-rectilinear halo orbit
(NRHO), with navigation and maneuver execution errors. Navigation comes either
from errors injected at each maneuver, as in the published studies, or from a
filter processing simulated Deep Space Network tracking. Linear covariance
analysis is validated against nonlinear Monte Carlo, and annual ΔV is attributed
to its sources.

![Annual ΔV by controller and error set](results/figures/annual_dv_by_controller.png)

*Mean annual ΔV (filled) and 99th percentile (open) of four stationkeeping
controllers under three published error sets, 1000 Monte Carlo trials each (95%
intervals are smaller than most markers). The coloured points omit solar
radiation pressure and read Davis et al.'s navigation errors per axis. Stars are
Davis et al.'s (2017) Monte Carlo means ± σ. The grey hexagons beside them are
x-axis crossing in their setup, with solar radiation pressure, reading their
errors as the length of the error vector: within 7% and 11% of their means.*

**Status: work in progress.** Done:
- the reference orbit;
- the error and disturbance models;
- three controllers;
- a Monte Carlo harness checked against published costs;
- linear covariance analysis checked against Monte Carlo;
- a navigation filter in the loop (EKF, checked against a UKF) on simulated
  ground tracking.

Not done yet: the variance-based attribution of annual ΔV, and the study of burn
and measurement placement.

## Problems

1. How does annual stationkeeping ΔV, in mean and 99th percentile, divide among
   navigation error, maneuver execution error, unmodelled accelerations and
   maneuver placement? A one-at-a-time linear covariance budget of mean annual ΔV
   by error source already exists for x-axis crossing control (Davis et al., AAS
   17-269, Table 5). What this repository adds is a variance-based (Sobol)
   attribution that includes interactions, the same attribution for the 99th
   percentile, and a check of the linear budget against Monte Carlo.
2. Where on the orbit should measurements and burns be placed, and how does that
   change when navigation error depends on orbit position?
3. How far is the standard x-axis crossing heuristic from a tuned linear-quadratic
   feedback policy under the same information?
4. Where does linear covariance analysis stop agreeing with nonlinear Monte Carlo?
5. Published stationkeeping costs inject an independent navigation error at each
   maneuver. Does that predict the cost when a filter processing ground tracking
   supplies the knowledge, and what in tracking and operations sets that
   knowledge?

## Methods

Built so far: the 9:2 NRHO reference orbit, seeded by single shooting from
[orbital-mechanics-jl](https://github.com/OrbitAR7/orbital-mechanics-jl) (through
[LiouvilleMixtures.jl](https://github.com/OrbitAR7/LiouvilleMixtures.jl)) and
refined by multiple shooting at the exact 9:2 period, with its state transition
matrix history and Floquet multipliers. Integration uses Vern9 at 1e-13. The
equations are in `docs/src/derivations.md`.

Error and disturbance models built so far:
- maneuver execution errors in the four-parameter Gates form (Oguri 2024);
- cannonball solar radiation pressure, with the Sun turning once per synodic
  month in the rotating frame;
- momentum-desaturation impulses;
- white process acceleration, with its covariance integrated along the orbit.

Parameter sets are taken from Davis et al. (AAS 17-269 and AAS 22-545), with every
reading of an ambiguous value stated in the derivations.

Controllers built so far, each tested without noise:
- x-axis crossing control as described by Davis et al. (2017);
- cancellation of the unstable Floquet mode;
- finite-horizon linear-quadratic control.

The first two do not hold the phase along the orbit; the third can, or not. With
its current placeholder weights it removes the whole deviation quickly and costs
four to seven times as much as the other two in the noise-free test, whether or
not it holds phase (see the derivations).

A Monte Carlo harness follows the procedure of Davis et al. (2017), with
checkpointed, reproducible runs. Its comparison with their
published costs is in `results/summary.md`.

Linear covariance analysis of the same loop: the dispersion is propagated
between apolune crossings with the monodromy matrix and each controller's
linearized gain, and gives the exact mean of the annual ΔV for the
linear-Gaussian model and a budget by error source. It is checked against the
nonlinear Monte Carlo as the navigation error grows (`results/summary.md`).

Navigation in the loop: an extended Kalman filter (EstimationToolkit.jl's, with
its UKF as a check) estimates position, velocity and the range bias of the
current pass. It processes range and range rate from the three Deep Space Network
complexes, as modelled by Newman and Davis (AAS 23-114): 1 m and 0.1 mm/s noise,
a 7.5 m range bias per pass, three 8-hour passes per revolution, and a data
cutoff 24 h before each maneuver. It knows the epochs of desaturations and
maneuvers but not their errors, and the controller sees its estimate. Station
geometry, the measurement model and the filter equations are in the
derivations.

Planned: Sobol sensitivity indices.

## Findings

Results so far cover the check against published costs, the comparison of
controllers (question 3), the validity of linear covariance analysis (question
4) and the filter in the loop (question 5). The attribution and placement
questions (1 and 2) wait for the sensitivity analysis. All numbers are from
`results/summary.md`: 1000 trials per case, 95% bootstrap intervals, annual ΔV
in m/s per year. Navigation errors are those of Davis et al. (2017) read per
axis unless stated.

- **With a filter in the loop, the cost is set by the desaturation after the
  data cutoff, not by how much the spacecraft is tracked.**
  - Setup: the Gateway baseline of Davis et al. (2022) (four desaturations per
    revolution, their execution errors) with x-axis crossing control, and the
    EKF on the tracking above. Over 200 trials the filter's errors match its
    covariance: mean NEES 5.95 against 6 (95% interval 5.93 to 6.07).
  - At the maneuver the filter's velocity error is 3.35 mm/s per axis (RMS) with
    three passes per revolution, 3.25 with continuous tracking and 3.27 with no
    tracking within 24 h of perilune. That is the size of the desaturation
    impulse three hours before the burn (3.33 mm/s per axis), which falls after
    the data cutoff. Tracking changes only the position error (0.13 km per axis
    with three passes, 0.06 continuous).
  - Annual ΔV does not follow the tracking. Continuous over three passes: 0.997
    [0.987, 1.008] in mean, 0.96 [0.92, 1.00] at the 99th percentile. No
    tracking near perilune over continuous: 1.005 [0.995, 1.015].
  - Moving that desaturation to before the last pass (0.78 of the period)
    lowers the velocity error to 2.14 mm/s per axis and annual ΔV by 7%: ratio
    0.928 [0.919, 0.936] in mean, 0.92 [0.88, 0.96] at the 99th percentile.
    Why the desaturation is placed just before the burn in operations is not
    modelled here.
  - Injected error predicts the filter's cost within 4%. With the filter's own
    average covariance at the maneuvers, drawn independently at each one, the
    cost is 4% higher than with the filter (filter over injected: 0.963 [0.953,
    0.972] with three passes, 0.954 [0.945, 0.964] continuous). The 99th
    percentiles agree within their intervals with three passes. Davis et al.'s
    injected Gateway error (1.5 km and 0.8 cm/s, 3σ per axis, displacing the
    spacecraft) gives 0.784 m/s per year, against 0.755 with the filter.
  - The shape of the error does not matter: an isotropic error of the same size
    costs the same as the filter's full covariance (1.001 [0.993, 1.010]). The
    filter's errors are nearly uncorrelated from one maneuver to the next
    (largest lag-one correlation 0.14), so that does not explain the 4%. A
    possible reason, not tested here: the filter's error is mostly a real
    impulse the controller has not yet seen, while an injected error is a
    fictitious one added to a deviation the controller sees in full.
  - The UKF agrees with the EKF: 0.997 [0.989, 1.004] in mean, with the same
    errors and consistency (200 trials). With continuous tracking, and with the
    desaturation moved, the filter is slightly conservative (mean NEES 5.84 and
    5.73, below the interval), though its RMS errors equal its σ within 1%.
  - Source: `scripts/filter_in_the_loop.jl`, rows "Navigation filter in the
    loop: accuracy and consistency" and "Annual ΔV with a filter in the loop and
    with injected error", and the figure below.

![Filter in the loop against injected navigation error](results/figures/filter_vs_injected.png)

*Mean annual ΔV (filled, with 95% intervals) and 99th percentile (open) with an
EKF in the loop under three tracking schedules and one desaturation timing,
with a UKF, and with injected navigation error: the filter's own average
covariance, an isotropic error of the same size, and Davis et al.'s (2022)
Gateway error. 1000 trials per case (the UKF 200).*

- **x-axis crossing costs 11–19% more than a tuned linear-quadratic controller
  given the same information, with burns at apolune.** The LQ weights were tuned
  for least mean annual ΔV on separate seeds, and both controllers ignore drift
  along the orbit.
  - Ratio of means (x-axis over LQ): 1.12 [1.11, 1.13] at low navigation error,
    1.19 [1.18, 1.20] at medium, 1.14 [1.13, 1.15] for the Gateway baseline of
    Davis et al. (2022).
  - The 99th percentile gap is larger than the mean gap only at medium error:
    1.37 [1.28, 1.46]. At low error there is no detectable gap in the tail
    (1.05 [1.00, 1.08]), and for the Gateway baseline it is 1.06 [1.03, 1.10].
    The expectation that the heuristic's tail would always be relatively worse
    holds only at the larger error.
  - The gap is not an artefact of the 0.15 cm/s minimum maneuver. Without it the
    ratios are 1.11, 1.19 and 1.12, and the linear analysis, which has no
    minimum maneuver, predicts 1.12, 1.13 and 1.13. At the medium level,
    nonlinearity adds about six points to the linear prediction.
  - Cancelling only the unstable Floquet mode costs the same as x-axis crossing
    at low error and for the Gateway set (ratios 1.00), and less at medium error
    (x-axis over Floquet 1.06 in mean, 1.28 at p99).
  - The gap depends on where the burn is made. In the linear analysis, with the
    LQ re-tuned at each phase, it is 1.12–1.13 for burns between phases 0.0 and
    0.3 and between 0.7 and 0.9 of the period after apolune, but only 1.01 at
    phase 0.4 and 1.09–1.10 from 0.45 to 0.6, around perilune. x-axis crossing
    and Floquet-mode control cost the same to within 0.4% at every phase there,
    so their difference at medium error in Monte Carlo is a nonlinear effect.
    The Monte Carlo runs maneuver at apolune only.
  - Source: `scripts/controller_comparison.jl`; the rows "Annual ΔV by controller
    and error set", "x-axis crossing against tuned linear-quadratic control" and
    "… with and without the minimum maneuver" in `results/summary.md`; the
    figure at the top. For the burn phase, `scripts/burn_phase_linear.jl`, row
    "x-axis crossing against tuned LQ by burn phase".
- **Holding phase is cheap without desaturations and expensive with them.**
  - The phase-holding LQ costs within 0.4% of the phase-free one at low error
    and 7% more at medium error.
  - With the four desaturation impulses per revolution of the Gateway baseline,
    it costs 1.73 times as much (1.19 against 0.69 m/s per year), with a 99th
    percentile of 2.50 m/s against 0.93.
  - An earlier version of the Monte Carlo harness applied only three of these
    four impulses: the one just before each burn was skipped. The Gateway rows
    were regenerated with all four; their means rose by under 2%.
  - Source: `scripts/controller_comparison.jl`, row "Annual ΔV by controller and
    error set", and the figure at the top.
- **Linear covariance analysis holds for the mean, and fails first in the tail
  and at perilune.**
  - These comparisons use an idealized loop, without solar radiation pressure
    and without the 0.15 cm/s minimum maneuver, so that the nonlinear and linear
    models differ only by linearization.
  - Against nonlinear Monte Carlo of x-axis crossing, its mean annual ΔV agrees
    within 1% up to three times Davis et al.'s low navigation error, and within
    6% at their medium level.
  - The 99th percentile agrees within 2% up to three times the low level, and is
    29% higher in Monte Carlo at the medium level.
  - Followed along the orbit, the dispersion is linear to within 2.5% everywhere
    up to three times the low level. At larger sizes it departs only right at
    perilune: the Monte Carlo velocity spread there is 4% smaller than the linear
    one at five times the low level, 9% at seven and 14% at ten (Davis et al.'s
    medium level). At that level the departure is confined to about ±0.015 of a
    period (±2.4 hours) around perilune: the velocity spread is up to 5% larger
    than linear just before and after perilune, and 14% smaller at perilune
    itself; outside that band the two agree within 1%. The sampling there is
    every 0.005 of a period.
  - The second-order prediction there reproduces the shift of the mean (0.13
    against 0.12 of the linear RMS) but not the change of spread. At second
    order the spread can only grow.
  - Per error source, the linear budget has the pattern of Davis et al.'s
    Table 5: navigation velocity error dominates, the x component most (65% of
    Σ E|u|²).
  - Source: `scripts/linear_covariance.jl`, rows "Linear covariance analysis
    against Monte Carlo, by size of the navigation error" and "Budget of annual
    ΔV by error source"; `scripts/linearity_along_orbit.jl`, row "Where linear
    propagation of the dispersion departs along the orbit"; the two figures
    below.

![Monte Carlo over linear prediction against dispersion size](results/figures/linear_vs_monte_carlo_by_size.png)

*Ratio of Monte Carlo to the linear covariance prediction of annual ΔV for
x-axis crossing control, as navigation and insertion errors grow from a tenth of
Davis et al.'s low level to their medium level (1000 trials per point; 95%
intervals). The shaded band is ±10%.*

![Linearity of the dispersion along the orbit](results/figures/linearity_along_orbit.png)

*RMS velocity spread (and, for three sizes, position spread) of the post-burn
dispersion over one revolution: nonlinear Monte Carlo (4000 samples) divided by
the linear prediction, at five dispersion sizes, with the second-order
prediction for the largest; s is the navigation and insertion error in
multiples of Davis et al.'s low level. The points are the phases tabulated in
`results/summary.md`: every 0.005 of a period between 0.45 and 0.55 (perilune
is 0.5), every 0.1 elsewhere; the right panel enlarges the region around
perilune. The dip at perilune is narrower than that spacing.*

- **Agreement with Davis et al. (2017).** Annual ΔV of x-axis crossing control
  agrees with their Table 7 (3233 km orbit, quiet spacecraft) within a factor of
  two under either reading of their navigation "3σ" (1000 trials per case).
  - Read as the length of the error vector, the agreement is within about 10%:
    ratios 1.07 at low and 1.11 at medium navigation error. **This reading was
    added after the per-axis results had been seen.**
  - Read per axis (the reading chosen first), the ratios are 1.86 and 1.99, the
    latter with an interval of 1.98 to 2.01, at the limit.
  - Neither reading is taken as the verdict on its own.
  - The cost rises 10.3 to 10.7 times from low to medium navigation error,
    against 9.9 in the paper.
  - The different force models and other assumption differences are tabulated in
    `results/summary.md`.
  - Source: `scripts/literature_comparison.jl`, row "Comparison with Davis et al.
    (2017)", and the stars and black-outlined markers in the figure at the top.
- **A failure mode of x-axis crossing targeting, and the high navigation level.**
  - Over a 6.5-revolution horizon the single-equation corrector can converge to
    a spurious 6 to 40 m/s burn that meets the target on a different orbit.
    With nothing to reject such roots, about 1% of medium-error trials accepted
    one and were lost.
  - The targeter now accepts a burn only if the orbit it predicts stays like the
    reference up to the target: plane crossings alternating between apolune and
    perilune, each within 10% of half a period. Otherwise it falls back to a
    shorter horizon, as the paper's procedure does when a solve fails.
  - An earlier version rejected burns above 2 m/s instead. That bound was
    checked at Davis et al.'s high navigation level (100 km, 100 cm/s), where
    it rejected legitimate burns at every horizon and failed 195 of 200 trials.
    With the orbit check, none of 1000 trials fails there under either reading
    (the paper: 0.6%). The mean is 46.7 m/s per year read per axis and 25.6 read
    as the vector length, 2.32 and 1.27 times their 20.13.
  - The fallbacks matter more as error grows. The 6.5-revolution horizon
    supplies 99% of burns at low error, about half at medium error (4.5
    revolutions nearly all the rest), and 3% at the high level, where 2.5 and
    0.5 revolutions supply most of them. The paper does not say how often its
    fallbacks were used.
  - The change left low-error results identical and moved medium-error means by
    under 0.01 m/s per year; the tables were regenerated.
  - Source: `scripts/high_navigation_check.jl`, row "x-axis crossing at Davis et
    al.'s high navigation level"; the `XAxisCrossing` docstring and
    `docs/src/derivations.md`.

## Verification

- 355 tests in the fast tier (369 with the full tier), run in CI on every push on Julia LTS (1.10)
  and current stable, plus a docs build. A full tier, weekly and on demand, adds
  a reduced literature comparison and a 200-trial check of the linear analysis
  against Monte Carlo. Line coverage of `src/` is above 99%.
- Reference orbit:
  - closure 1e-13 after one period;
  - agreement with an independent integrator to 4e-13;
  - symplectic monodromy matrix;
  - agreement with JPL's periodic-orbit catalogue to 1e-12 in state and
    Jacobi constant, for the catalogue orbit nearest in period (JPL's own 9:2
    member, in its time unit, is a different orbit);
  - the 9:2 orbit itself lies on JPL's family: interpolated to its period, the
    catalogue's Jacobi constant and stability index agree within 2.2e-9 and
    1.5e-8;
  - its stability index, 1.323, matches the "approximately 1.3" of Davis et al.
    (2022). No published Jacobi constant for the 9:2 orbit was available to
    test against, so that value is a regression check only.
- Error models: sample covariances against the analytic covariances, and solar
  radiation pressure against a hand calculation.
- Controllers, without noise, from a 1 km and 1 cm/s deviation:
  - the linear-quadratic controller returns to the reference;
  - x-axis crossing and Floquet-mode control remove the unstable component (to
    1% and 0.01% of its initial size) and stay within 3.1 km of the orbit, but
    leave the neutral components, settling 0.86 km from the reference orbit and
    drifting along it, as their design implies;
  - all three spend nothing without a deviation, and each linearized gain
    reproduces its nonlinear command to first order.
- Navigation filter:
  - station kinematics, range rate as the time derivative of range, and the
    measurement Jacobian against finite differences;
  - the filter's prediction (scaled STM and integrated process noise) against
    the propagation functions;
  - consistency over 200 closed-loop trials (above), and a UKF check;
  - every scheduled desaturation is applied once (a test counts them).
- Linear covariance analysis:
  - against sampling on a linear test loop;
  - against nonlinear Monte Carlo on the orbit (above);
  - the expected length of a Gaussian impulse against its closed form;
  - the second-order moments against sampling.
- Monte Carlo runs are reproducible to the bit: rerunning the published
  comparison from a clean checkout reproduced all 10 000 trials exactly.

## Gaps

- **Dynamics.** Circular restricted three-body truth and reference, with
  cannonball solar radiation pressure in the Earth-Moon plane at 1 au. Not
  modelled: ephemeris effects, lunar gravity harmonics, eclipses. The
  published costs we compare with come from ephemeris models.
- **Navigation.**
  - The filter's dynamics are the truth's (CR3BP), apart from white process
    noise. Newman and Davis's filter also carries mass, SRP-area and
    lunar-gravity errors, and a range-rate bias, none of which is modelled here.
  - The Earth's equator is taken as the plane of the Moon's orbit (they differ
    by 18° to 29°). Measurements are instantaneous and geometric (no light time
    or media delays). The 10-minute sample spacing and 10° elevation mask are
    assumed, not from the papers.
  - The filter runs with x-axis crossing control only, with maneuvers at
    apolune.
- **Error readings.** Davis et al.'s error statements can be read two ways ("3σ"
  per axis or of the vector length; fixed execution error as a Gaussian or of
  fixed size). Both readings are reported; the vector reading was added after
  the per-axis results were seen.
- **Controllers.**
  - SRP was left out of the controller comparison, because only x-axis crossing
    carries a force model. With it, x-axis crossing cost changed by under 1%.
  - Two of the tuned LQ weight pairs lie on the edge of the tuning grid. There
    the velocity weight has no effect any more: the linear analysis, searched
    out to 10⁹, finds the same limit.
  - Monte Carlo maneuvers are at apolune only. Placement is studied only in the
    linear analysis so far.
- **Linear analysis.** It omits the minimum maneuver, the fallback horizons
  (which supply about half the burns at medium navigation error), desaturations
  and SRP (except as process noise). The phase-holding LQ has no linear form in
  its crossing-plane coordinates.
- **Reference orbit.**
  - The perilune radius is 3249.3 km, against "approximately 3233 km" in Davis
    et al. (AAS 17-269), which states no mass ratio or units. The 16 km
    difference is recorded, not tuned away.
  - The 9:2 member of the CR3BP family depends on the characteristic time
    unit: with the units of JPL's periodic-orbit catalogue it has a perilune
    radius of 2936 km instead.
- **Not yet done:** the variance-based (Sobol) attribution, and burn and
  measurement placement (with the filter, where its knowledge varies around the
  orbit).

## Reproduce

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts -t auto scripts/reproduce_all.jl
```

The last command regenerates every table in `results/summary.md` and every
figure in `results/figures/`, in about two and a half hours on 12 threads. Each script
checkpoints its Monte Carlo runs and can be run on its own. No external data is
used (see `data/MANIFEST.md`).
