# Derivations

## Nondimensional units

The Earth-Moon circular restricted three-body problem is written in units where
the distance between the primaries is one, the sum of their masses is one, and
their angular rate about the barycentre is one. With gravitational parameters
``GM_1`` (Earth) and ``GM_2`` (Moon) and separation ``l^*``,

```math
\mu = \frac{GM_2}{GM_1 + GM_2}, \qquad
t^* = \sqrt{\frac{{l^*}^3}{GM_1 + GM_2}}, \qquad
v^* = \frac{l^*}{t^*}, \qquad a^* = \frac{l^*}{{t^*}^2}.
```

With the constants of `OrbitalMechanics.EARTH_MOON` (``GM_1`` = 398600.4418
km³/s², ``GM_2`` = 4902.800066 km³/s², ``l^*`` = 384 400 km) this gives
``\mu \approx 0.0121506``, ``t^* \approx 4.343`` days and ``v^* \approx 1.0245``
km/s.

## The 9:2 resonance

The 9:2 NRHO completes nine revolutions in two synodic months, so its period is
``T = \tfrac{2}{9} T_\text{syn}``. With ``T_\text{syn}`` = 29.530588853 days this
is 6.5624 days, about 1.511 nondimensional units, and a year is 55.66
revolutions. The Sun direction, seen in the rotating frame, turns once per
synodic month, so the Sun geometry repeats every nine revolutions.

## Equations of motion and the state transition matrix

In the rotating frame, with ``\mathbf{x} = (\mathbf{r}, \mathbf{v})``,

```math
\ddot x - 2\dot y = \frac{\partial U}{\partial x}, \quad
\ddot y + 2\dot x = \frac{\partial U}{\partial y}, \quad
\ddot z = \frac{\partial U}{\partial z}, \qquad
U = \tfrac12 (x^2 + y^2) + \frac{1-\mu}{r_1} + \frac{\mu}{r_2},
```

with ``r_1`` and ``r_2`` the distances from the Earth at ``(-\mu, 0, 0)`` and the
Moon at ``(1-\mu, 0, 0)``. The vector field and its Jacobian ``A = \partial
\mathbf{f}/\partial\mathbf{x}`` are those of OrbitalMechanics.jl. The state
transition matrix obeys ``\dot\Phi = A(\mathbf{x}(t))\,\Phi``, ``\Phi(t_0, t_0) =
I``, integrated together with the state (Vern9, tolerances ``10^{-13}``).

The Jacobi constant ``C = 2U - |\mathbf{v}|^2`` is conserved. The flow preserves
the symplectic form of the rotating-frame coordinates,
``\Phi^\mathsf{T}\Omega\Phi = \Omega`` with

```math
\Omega = \begin{pmatrix} W - W^\mathsf{T} & I \\ -I & 0 \end{pmatrix}, \qquad
W = \begin{pmatrix} 0 & -1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix},
```

because the canonical momentum is ``\mathbf{p} = \mathbf{v} + \hat{\mathbf{z}}
\times \mathbf{r}`` (LiouvilleMixtures.jl, `symplectic_form`). In particular
``\det\Phi = 1``.

## Multiple shooting at a fixed period

Split one period ``T`` into ``N`` segments of length ``h = T/N`` with patch states
``X_1, \dots, X_N``. With ``\varphi_h`` the flow over ``h`` and ``X_{N+1} \equiv
X_1``, the unknowns ``X = (X_1, \dots, X_N) \in \mathbb{R}^{6N}`` must satisfy

```math
F_i(X) = \varphi_h(X_i) - X_{i+1} = 0 \quad (i = 1,\dots,N), \qquad
F_{N+1}(X) = y(X_1) = 0 .
```

The first ``6N`` equations say that the segments join and that the last one
returns to the start; the last fixes the phase on the xz-plane. The Jacobian has
block rows ``[\dots\ \Phi_i\ \dots\ -I\ \dots]`` with ``\Phi_i =
\Phi(t_i + h, t_i)`` in block column ``i`` and ``-I`` in column ``i+1``, plus the
row ``e_2^\mathsf{T}`` for the phase.

For an autonomous Hamiltonian flow at fixed ``T`` the ``6N`` continuity equations
are not independent: the flow direction is in their null space (a shift along the
orbit), which the phase row removes, and the Jacobi integral makes one
combination of the equations redundant. The ``6N+1`` equations in ``6N``
unknowns are therefore consistent at the solution and solved by Gauss-Newton,
``X \leftarrow X - J^{+} F`` (QR least squares), until ``\max|F| < 10^{-12}``.

Near the 9:2 NRHO the period changes slowly along the halo family (about 2,900
km of perilune radius per day of period), so ``J`` has a small singular value
(``\approx 3\times10^{-5}``, condition number ``\approx 10^7``). The correction
converges from patch states perturbed by ``10^{-5}``. It does not converge from a
seed whose period differs by 0.01 days: change the period by continuation.

## Monodromy matrix and Floquet multipliers

The monodromy matrix is ``M = \Phi(T, 0) = \Phi_N \cdots \Phi_1``. Seen from epoch
``t`` it is ``M(t) = \Phi(t+T, t) = \Phi(t,0)\,M\,\Phi(t,0)^{-1}``, with the same
eigenvalues (the Floquet multipliers) and eigenvectors carried by the flow,
``v(t) \propto \Phi(t,0)\,v(0)``. The code composes ``\Phi(t_2, t_1)`` from the
stored segment matrices and short propagations at the ends, and never inverts a
matrix.

Because ``M`` is symplectic its multipliers come in pairs ``(\lambda,
1/\lambda)``. For the 9:2 NRHO there are three pairs: a real unstable pair
(``\lambda \approx -2.19``), a pair on the unit circle, and the trivial pair at
``+1``. The stability index is ``\nu = \tfrac12(|\lambda_\text{max}| +
1/|\lambda_\text{max}|)`` (Davis et al., AAS 17-269, eq. 1).

**The trivial pair cannot be resolved to ``10^{-8}``.** The eigenvalue ``+1`` of a
periodic orbit in an autonomous Hamiltonian system is double but has a single
eigenvector (the flow direction ``\mathbf{f}``); the second direction (along the
family) is a generalized eigenvector, ``(M - I)\,w = c\,\mathbf{f}``. A Jordan block
is not robust: if ``M`` carries an error of size ``\delta``, the double root
``(\lambda - 1)^2 = 0`` becomes ``(\lambda - 1)^2 \approx c\,\delta`` and the two
eigenvalues split by ``\sqrt{c\,\delta}``. Here the product of segment matrices
and a single integration differ by ``\delta \approx 6\times10^{-10}``, which
predicts a split of ``2.4\times10^{-5}``; the observed split is
``2.1\times10^{-5}``. Their product stays at ``1 - O(\delta)``, so the reciprocal-pair
test is applied to products, ``|\lambda_i\lambda_j - 1|``, for all three pairs.

## Comparisons with published values, and which mass ratio each uses

| Comparison | Mass ratio | Units | Result |
|---|---|---|---|
| JPL periodic-orbit catalogue, row nearest the 9:2 period (period 1.5111054628730460 TU) | JPL's, 1.215058560962404e-02 | nondimensional only | JPL's state closes to 1.1e-12; correcting from it reproduces the state to 3.5e-12, the Jacobi constant to 1.3e-13 and the stability index to 2.5e-12 |
| This package's 9:2 orbit against the catalogue family, interpolated in period (rows 8 to 10) | this package's, 1.2150584078e-02 | nondimensional only | Jacobi constant within 2.2e-9, stability index within 1.5e-8 |
| Davis et al. (AAS 22-545, p. 2): stability index "approximately 1.3" | this package's | — | 1.323 |
| Davis et al. (AAS 17-269, p. 3): perilune radius "approximately 3233 km" | this package's (paper states none) | km, with l* = 384 400 km | 3249.3 km, not matched (see below) |

This package's mass ratio is ``GM_\text{Moon} / (GM_\text{Earth} + GM_\text{Moon})``
from the constants of OrbitalMechanics.jl; it is 1.5e-9 below JPL's, which moves
the Jacobi constant by less than 1e-9 at a given nondimensional period.

**The 9:2 member depends on the time unit.** The resonance fixes the period in
days, ``T = \tfrac{2}{9} T_\text{syn}``, but the CR3BP has only one parameter,
``\mu``, so which family member that is depends on ``t^*``. This package uses
``l^* = 384\,400`` km and ``t^* = \sqrt{{l^*}^3 / (GM_1 + GM_2)}`` (4.343 days), so
the 9:2 period is 1.51120 nondimensional and the perilune radius 3249.3 km
(``\nu`` = 1.323). With JPL's units (``t^*`` = 382 981.29 s) the same 6.5624 days is
1.48046 nondimensional: a different family member with perilune 2936 km (with
JPL's ``l^*``) and ``\nu`` = 1.256. Davis et al.'s 3233 km lies between the two, so
the difference from that paper is most likely a different choice of
characteristic units, which the paper does not state. The reference orbit here
keeps this package's units throughout; changing them would change the orbit, not
just its scale.

## Execution errors (Gates model)

For a commanded impulse ``\mathbf{u}`` with ``\hat{\mathbf{u}} = \mathbf{u}/|\mathbf{u}|``,
the execution error is zero-mean Gaussian with covariance

```math
P(\mathbf{u}) = \sigma_m^2\,\hat{\mathbf{u}}\hat{\mathbf{u}}^\mathsf{T}
 + \sigma_p^2\,(I - \hat{\mathbf{u}}\hat{\mathbf{u}}^\mathsf{T}), \qquad
\sigma_m^2 = \sigma_1^2 + \sigma_2^2|\mathbf{u}|^2, \quad
\sigma_p^2 = \sigma_3^2 + \sigma_4^2|\mathbf{u}|^2,
```

the four-parameter form of Oguri (2024, eqs. 9–10) after Gates (1963): fixed and
proportional magnitude errors along the burn, and fixed and proportional pointing
errors across it. Oguri writes ``P = T\,\mathrm{diag}(\sigma_p^2, \sigma_p^2,
\sigma_m^2)\,T^\mathsf{T}`` with ``T`` built from the z axis; since both pointing
axes have the same variance, any orthonormal pair perpendicular to
``\hat{\mathbf{u}}`` gives the same ``P``. The error depends on the commanded
impulse, so its covariance in a linear covariance analysis is
``\mathbb{E}[P(\mathbf{u})] = \sigma_3^2 I + \sigma_2^2\,\mathbb{E}[\mathbf{u}\mathbf{u}^\mathsf{T}]
+ \sigma_4^2(\mathbb{E}|\mathbf{u}|^2 I - \mathbb{E}[\mathbf{u}\mathbf{u}^\mathsf{T}])
+ (\sigma_1^2 - \sigma_3^2)\,\mathbb{E}[\hat{\mathbf{u}}\hat{\mathbf{u}}^\mathsf{T}]``.
The proportional terms are exact in second moments. The fixed terms need
``\mathbb{E}[\hat{\mathbf{u}}\hat{\mathbf{u}}^\mathsf{T}]``, which is not a function
of the covariance of ``\mathbf{u}`` alone. When ``\sigma_1 = \sigma_3`` (an
isotropic fixed part, as in both published sets used here) that term vanishes.

**Published sets, and how they are read.** Davis et al. (AAS 22-545, p. 2) give 3σ
values: 1.5% in magnitude, 1° in direction, and a fixed 1.42 mm/s in a random
direction. Read here as ``\sigma_2`` = 0.5%, ``\sigma_4`` = (1/3)°, and an isotropic
fixed part with ``\sigma_1 = \sigma_3`` = 0.473 mm/s per axis. Davis et al. (AAS
17-269, p. 9) give either a fixed 0.03 cm/s (3σ) in a random direction, read as
0.1 mm/s per axis, or 1% (1σ) of the magnitude. Whether "3σ in a random direction"
means the magnitude or each axis is not stated; per axis is assumed.

## Solar radiation pressure

Cannonball model, with the Sun in the Earth-Moon plane at 1 au and infinitely far
away:

```math
\mathbf{a}_\text{SRP}(t) = -\frac{S_\odot}{c}\,C_r\,\frac{A}{m}\,\hat{\mathbf{s}}(t), \qquad
\hat{\mathbf{s}}(t) = (\cos\theta, \sin\theta, 0), \quad
\theta(t) = \theta_0 - \frac{2\pi t}{T_\text{syn}},
```

with ``S_\odot`` = 1361 W/m² (IAU 2015 Resolution B3) and ``c`` exact. In the
rotating frame the Sun turns clockwise once per synodic month. Neglected: the
5.1° inclination of the lunar orbit to the ecliptic, the parallax of the Sun
across the Earth-Moon system (under 0.3°), the eccentricity of the Earth's orbit
(±1.7% in distance, ±3.4% in pressure), and eclipses. The acceleration depends on
time only, so it moves the trajectory but adds nothing to the variational
equations.

For the Gateway-like spacecraft of Davis et al. (AAS 17-269, p. 9: 25 848 kg,
50 m², ``C_r`` = 2) the magnitude is ``4.540\times10^{-6} \cdot 2 \cdot 50 / 25\,848
= 1.756\times10^{-8}`` m/s². Starting at apolune, it displaces the orbit by
about 47 km by the next perilune. At that size, second-order terms make the
linear (STM) prediction of the displacement about 1e-4 off in relative terms.
Truth runs draw ``C_r`` and ``A`` once per run with 1σ errors of 10% and 5%.

## Desaturation impulses and white acceleration

Desaturations are isotropic Gaussian impulses at fixed orbital phases. For the
Gateway baseline (Davis et al., AAS 22-545, p. 2): four per revolution, 1 cm/s
3σ, read as 1/3 cm/s per axis. The phases 0.48, 0.50, 0.52 (around perilune) and
0.98 (just before an apolune burn) are assumed; the paper gives no timing.

White acceleration with per-axis power spectral density ``q`` accumulates the
state covariance

```math
Q(t) = \int_0^t \Phi(t,\tau)\,B q B^\mathsf{T}\,\Phi(t,\tau)^\mathsf{T} d\tau,
\qquad \dot Q = A Q + Q A^\mathsf{T} + B q B^\mathsf{T}, \quad B = \begin{pmatrix}0\\ I\end{pmatrix},
```

integrated with the state. In Monte Carlo runs it is applied as a constant
acceleration over each interval ``\Delta t`` with per-axis variance ``q/\Delta t``,
which has the same covariance to ``O((\Delta t/t)^2)``. Davis et al. (AAS 17-269,
Table 4, p. 10) use ``q`` = 3.0444e-16 m²/s³ as the process-noise equivalent of SRP
mismodelling.

## Stationkeeping controllers

All three apply one impulse per revolution, by default at apolune, where Davis et
al. (AAS 17-269, p. 6) place it because errors applied near perilune destabilize
the orbit.

**x-axis crossing control** (Davis et al. 2017, pp. 6–7). At the maneuver epoch
``t``, find the impulse ``\mathbf{u}`` that makes the rotating x-velocity at the
xz-plane crossing near perilune, ``h`` revolutions downstream (``h`` = 6.5),
equal to the reference value there. Let ``\mathbf{x}_s`` be the state at the
predicted crossing time ``\tau`` and ``\Phi = \partial\mathbf{x}_s/\partial\mathbf{x}(t)``.
Moving the crossing to keep ``y = 0`` gives ``\delta\tau = -\Phi_{2\cdot}\delta\mathbf{x}/\dot y``,
so the x-velocity at the crossing has gradient

```math
\mathbf{g} = \left(\Phi_{4\cdot} - \frac{\ddot x}{\dot y}\,\Phi_{2\cdot}\right) B ,
```

and the minimum-norm Newton step for the residual ``r = v_x - v_{x,\text{ref}}`` is
``\mathbf{u} \leftarrow \mathbf{u} - \mathbf{g}\,r/|\mathbf{g}|^2``. If it fails, the
horizon falls back to 4.5, 2.5 and 0.5 revolutions, as in the paper. One equation
cannot pin down the orbit: the loop settles on a nearby periodic orbit with a
perpendicular perilune crossing, which may differ slightly in period, so the
phase drifts along the reference.

**Floquet-mode control.** With unstable multiplier ``\lambda_u`` of ``M(\tau) =
\Phi(\tau+T,\tau)``, right eigenvector ``\mathbf{v}_u`` and left eigenvector
``\mathbf{w}_u`` (``\mathbf{w}_u^\mathsf{T}\mathbf{v}_u = 1``), the unstable coordinate of a
deviation is ``c = \mathbf{w}_u^\mathsf{T}\delta\mathbf{x}``. The impulse that zeros it
with the least ``|\mathbf{u}|`` solves ``\mathbf{w}_u^\mathsf{T}(\delta\mathbf{x} + B\mathbf{u}) =
0``: ``\mathbf{u} = -c\,\mathbf{w}_v/|\mathbf{w}_v|^2``. The deviation is taken from the
nearest point of the reference, ``\tau^* = \arg\min_\tau |\mathbf{r} -
\mathbf{r}_\text{ref}(\tau)|``, not from ``\mathbf{x}_\text{ref}(t)``. This matters.
Without control of phase, the deviation measured at the same time grows linearly
with the drift along the orbit (about 90 km in a year after a 1 km, 1 cm/s
start). Its nonlinear part then leaks into ``c``: over the year the phase-locked
version spends 22.6 mm/s, still about 0.9 mm/s per revolution at the end, while
the phase-free one spends 3.8 mm/s, nearly all in its first burn.

**Linear-quadratic control.** With one impulse per revolution at phase ``\phi``, the
deviation obeys ``\delta\mathbf{x}_{k+1} = M(\delta\mathbf{x}_k + B\mathbf{u}_k)``, with
``M = \Phi(\phi T + T, \phi T)``. This is time-invariant, so a finite-horizon
Riccati recursion with ``A = M``, ``G = MB`` and weights from Bryson's rule gives
one gain ``K``, applied as ``\mathbf{u} = -K\delta\mathbf{x}`` with ``\delta\mathbf{x} =
\mathbf{x} - \mathbf{x}_\text{ref}(t)``. By default it also holds the phase; with
`phase_free = true` the deviation is taken from the nearest point of the orbit,
as for the Floquet controller. In the noise-free return from 1 km and 1 cm/s
(the fixed test deviation) the phase-holding version costs 26.2 mm/s and the
phase-free one 22.2 mm/s, against 3.8 and 5.9 mm/s for the other two. Holding
phase accounts for the smaller part of the difference. Most of it is the Bryson
weights used so far (10 km, 10 mm/s), which remove the whole deviation within a
few revolutions, including its centre and family components, which the other
two leave alone. (With a different deviation drawn earlier the two LQ versions
cost 29.3 and 29.5 mm/s, so the split depends on the direction of the
deviation.) The weights are placeholders until
they are tuned on held-out seeds.

**Minimum maneuver.** With Davis et al.'s 0.15 cm/s threshold, corrections below it
are skipped and the deviation grows by the unstable multiplier (×2.19 per
revolution) until one exceeds it. Even from round-off alone this gives a limit
cycle: a 2 mm/s burn about every 8 revolutions after the first 23, about 10 mm/s
per year. The threshold is a nonlinearity that linear covariance analysis cannot
represent.

## Monte Carlo of the closed loop

Each trial draws from its own `Xoshiro(seed)` in a fixed order, so results do
not depend on threading, and every configuration uses the same seeds (common
random numbers). Following Davis et al. (AAS 17-269, p. 11), a trial:

1. disperses the initial state at apolune by the insertion error;
2. draws the reflectivity error once;
3. at each apolune crossing of the spacecraft, computes the command from the
   true state with the nominal force model;
4. displaces the spacecraft by a navigation error (or, in the knowledge-error
   variant, shows the controller ``\mathbf{x} + \mathbf{e}`` and leaves the
   spacecraft alone);
5. skips the burn if it is below 0.15 cm/s, otherwise executes it with an
   execution error;
6. draws the area error and propagates under the truth SRP to the next apolune
   crossing.

Desaturation impulses are applied in windows that run without a break from one
maneuver to the next: from the maneuver to mid-revolution, from there to 0.9 of a
period, and from there to the next apolune crossing. A first version stopped the
second window at 0.9 of a period and then searched directly for the crossing,
so the Gateway baseline's desaturation at 0.98 of the period, just before each
burn, was never applied: 3 impulses per revolution instead of 4. This affected
the Gateway rows of the controller comparison, which were regenerated (the
linear analysis has no desaturations). A test now counts the impulses.

The desaturation phases are counted from each maneuver, the spacecraft's own
apolune crossing: the impulses of the revolution that began at ``t_m`` fall at
``t_m + pT``. A second version counted them on the reference's clock. Under
x-axis crossing control the spacecraft drifts along the orbit, by 3.2 hours RMS
over 50 revolutions in a desaturation-only run (up to 7 hours), so the
"perilune" impulses drifted off perilune, where an impulse costs about twice as
much as 0.02 of a period away. That made desaturations about 9% cheaper than
the linear analysis predicts, which the attribution study's Monte Carlo check
found. Davis et al. tie the impulses to orbit events ("near apolune prior to OM
burns", "centered around perilune"), and the tracking passes of the filter were
already timed from each maneuver. Every result with desaturations was
regenerated.

Maneuvers follow the spacecraft's own apolune crossings, not the reference's
clock. Controllers that do not hold phase let the spacecraft drift along the
orbit, by half a revolution within a year at medium navigation error. On the
reference clock the "apolune" maneuvers then fall near perilune and the
targeter aims at the wrong crossing; that is what made a first version of the
harness fail. Annual ΔV is the total commanded ΔV divided by the time flown.
Summary statistics carry percentile-bootstrap intervals (2000 replicates).

**Two readings of the published errors.** Davis et al. give navigation errors as
"3σ knowledge error of 1 km in position and 1 cm/s in velocity". Read per axis,
the per-axis 1σ is 1/3 km. Read as the length of the error vector, it is
``1/(3\sqrt{3})`` km. The per-axis reading was chosen first (their linear budget
lists errors per component); at low navigation error it gives about twice the
paper's annual cost. The vector reading was added afterwards and is reported
alongside; neither replaces the other. Because the cost at low error scales
linearly with the navigation σ, the two differ by ``\sqrt{3}``. The fixed
execution error is likewise read two ways (fixed magnitude in a random
direction, per Table 2; or Gaussian, per the linear covariance text). It makes
almost no difference here, as their own budget (Table 5) suggests.

**Spurious targeting solutions.** The x-axis crossing corrector solves one
equation in three unknowns over 6.5 revolutions, through six perilune passages.
That equation has roots far from the small correction wanted. A burn of several
metres per second can put the spacecraft on a quite different orbit that also
meets the target x-velocity at some crossing. In the Davis et al. comparison at
medium navigation error (per-axis reading), with nothing to reject them, 9 and
12 of 1000 trials (and 26 of 1000 with knowledge error) accepted such a root, of
6.5 to 40 m/s. The next apolune then came about 1.27 periods later, and the
trial was lost.

A converged solution is therefore accepted only if the trajectory it predicts
behaves like the reference up to the target (`same_orbit`): its xz-plane
crossings alternate between the apolune and perilune sides, each within 10% of
half a reference period after the last, and the target is the last of them.
Otherwise the solve counts as failed and the horizon falls back, as Davis et al.
do when the corrector fails. In the spurious roots examined, the first
half-revolution was off by 100% or more. In legitimate corrections it was off by
at most 1% at medium navigation error and 3.1% at the high level (100 km,
100 cm/s), where burns of several m/s are legitimate.

An earlier version rejected any converged burn above 2 m/s instead. That fixed
bound worked at medium error but not at the high level, where it rejected
legitimate burns at every horizon and 195 of 200 trials failed. With the orbit
check, none of 1000 trials fails there under either reading of "3σ" (Davis et
al. report 0.6%). The mean annual ΔV is 46.7 m/s per year read per axis and
25.6 read as the vector length, 2.32 and 1.27 times their 20.13
(`scripts/high_navigation_check.jl`).

The crossing finder inside the corrector also changed. When Newton's method
fails, or lands on a crossing more than a quarter period from its guess, it now
searches a bracket of ± a quarter period instead of giving up. This rescues
some 6.5-revolution solves that were abandoned before. At low navigation error
no reported trial changed. At medium error, in the configurations compared, 3
to 7% of trials took a different path. Every reported mean moved by less than
0.01 m/s per year, inside its interval, and 99th percentiles by up to 0.09 m/s
per year (1.5%). The tables were regenerated.

**How often the fallbacks are used.** At Davis et al.'s low navigation error the
6.5-revolution horizon supplies 99% of burns. At medium error it supplies about
half, and 4.5 revolutions nearly all the rest. At the high level it supplies 3%,
and 2.5 and 0.5 revolutions supply most burns, so there the controller is in
effect a short-horizon targeter. Davis et al. do not report how often their
fallbacks were used.

## Navigation filter in the loop

The injected errors above follow the published stationkeeping studies: an
independent Gaussian knowledge error at each maneuver. With
[`FilterNavigation`](@ref) the controller instead sees the estimate of a filter
that processes simulated ground tracking, so its error is whatever the tracking,
the desaturations and the execution errors leave.

**Tracking.** Range and range rate from the three Deep Space Network complexes,
modelled after Newman and Davis (AAS 23-114) and Newman, Davis and Cryan (AAS
21-345): noise 1 m and 0.1 mm/s (1σ), and a range bias of 7.5 m (1σ) drawn for
each pass and constant within it. Their uncrewed schedule has three 8-hour
passes per revolution: after the maneuver, ending 24 h before perilune; from
24 h after perilune; and ending 24 h before the next maneuver, which is the data
cutoff for targeting. Their crewed case is tracked continuously. Samples are
10 minutes apart and need 10° of elevation (both assumed here). Within a pass one
station tracks at a time, the visible one that will see the longest unbroken run
of samples on the reference orbit; when it sets, the next takes over with a new
bias.

A station at latitude ``\varphi`` and east longitude ``\lambda`` on a spherical
Earth of radius ``R_\oplus`` whose equator is the rotating frame's xy-plane is
at

```math
\mathbf{r}_s(t) = (-\mu, 0, 0)^\mathsf{T}
  + R_\oplus (\cos\varphi\cos\theta,\ \cos\varphi\sin\theta,\ \sin\varphi)^\mathsf{T},
\qquad \theta = \theta_0 + \lambda + (\omega_\oplus t^* - 1)\, t,
```

with ``\theta_0`` drawn uniformly for each trial. ``\omega_\oplus t^* - 1`` is the
Earth's rotation rate relative to the rotating frame in nondimensional units.
With ``\mathbf{d} = \mathbf{r} - \mathbf{r}_s`` and
``\mathbf{w} = \mathbf{v} - \dot{\mathbf{r}}_s``, the measurements are

```math
\rho = \lVert \mathbf{d} \rVert + b, \qquad
\dot\rho = \frac{\mathbf{d}\cdot\mathbf{w}}{\lVert \mathbf{d} \rVert}.
```

Both are the same in the rotating and an inertial frame, since the frame's
rotation adds to ``\mathbf{w}`` a component perpendicular to ``\mathbf{d}``. The
Jacobian is ``\partial\rho/\partial\mathbf{r} = \hat{\mathbf{d}}^\mathsf{T}``,
``\partial\dot\rho/\partial\mathbf{r} = (\mathbf{w} - \dot\rho\,\hat{\mathbf{d}})^\mathsf{T}/\lVert\mathbf{d}\rVert``,
``\partial\dot\rho/\partial\mathbf{v} = \hat{\mathbf{d}}^\mathsf{T}`` and
``\partial\rho/\partial b = 1``.

Not modelled: light time, media delays, the range-rate bias, the 18° to 29°
inclination of the Earth's equator to the Moon's orbit, and the mass, SRP-area
and lunar-gravity mismodelling of Newman and Davis's filter.

**Filter.** EstimationToolkit.jl's EKF, or its UKF as a check, estimates the
state and the current pass's range bias. Its dynamics are the CR3BP, as for the
truth, with white process acceleration of Davis et al.'s SRP-equivalent level
(3.0444e-16 m²/s³ per axis). One integration of state, STM and process-noise
covariance,

```math
\dot{\Phi} = A\Phi, \qquad \dot Q = A Q + Q A^\mathsf{T} + B q B^\mathsf{T},
```

serves the EKF's prediction. The filter knows the epochs of the desaturations and
adds their covariance (``\sigma^2 I`` in velocity) when it reaches one. At a
maneuver it adds the commanded impulse to its estimate and the Gates covariance
of the execution error to its covariance. At the start of each pass the bias
estimate restarts from zero with the 7.5 m prior. The initial estimate is the
reference state, with the insertion dispersion as its covariance.

The filter works in scaled coordinates (km, mm/s and metres of range bias). In
nondimensional units the covariance entries are near ``10^{-16}``, and the UKF's
fallback that adds ``10^{-10}`` to a covariance that has lost positive
definiteness would swamp them.

**Comparisons.** Consistency: over 200 trials the average NEES at each maneuver
should lie in the 95% χ² interval. Reduction: replacing the filter by an injected
knowledge error with the filter's average covariance at the maneuvers
([`InjectedCovariance`](@ref)), drawn independently at each maneuver, should give
the same cost if only the size and shape of the error matter. Any difference
comes from what independent injection leaves out: the filter's error at one
maneuver is correlated with the next, and with the true deviation. The results
are in `results/summary.md`.

## Linear covariance analysis

**State and timing.** The dispersion ``\delta\mathbf{x}`` is the deviation from the
reference at the apolune crossing of the xz-plane, just before the maneuver. In
the Monte Carlo the spacecraft maneuvers at its own crossing, not at a fixed
time. A deviation at fixed time maps to the crossing by ``\Pi = I -
\mathbf{f}\mathbf{e}_2^\mathsf{T}/f_2``, because the crossing moves by ``\delta\tau =
-\delta y/\dot y``. From one crossing to the next, ``\delta\mathbf{x} \leftarrow \Pi
M \delta\mathbf{x}``, with ``M`` the monodromy matrix from apolune. ``\Pi\mathbf{f} =
0``: drift along the orbit is not a dispersion here.

**Linear gains.** Each controller is linearized as ``\mathbf{u} = -K\delta\mathbf{x}``.
For x-axis crossing control, with ``\mathbf{g}`` the gradient of the crossing
x-velocity ``h`` periods ahead (including the shift of the crossing time) and
``\mathbf{g}_u = B^\mathsf{T}\mathbf{g}``, the minimum-norm correction is
``K = \mathbf{g}_u\mathbf{g}^\mathsf{T}/|\mathbf{g}_u|^2``. For the Floquet controller
``K = \mathbf{w}_v\mathbf{w}_u^\mathsf{T}/|\mathbf{w}_v|^2``. For phase-free LQ it is
its gain times the projection that removes motion along the orbit. All three
satisfy ``K\mathbf{f} = 0``. The x-axis crossing gain reproduces the nonlinear
corrector's command for a 1e-7 deviation to 4e-6 relative.

**Recursion.** With navigation error ``\mathbf{e} \sim N(0, R)`` and execution error
covariance ``W``, in Davis et al.'s procedure (the error displaces the
spacecraft after targeting)

```math
U = KPK^\mathsf{T}, \qquad
P^+ = (I - BK)P(I - BK)^\mathsf{T} + R + BWB^\mathsf{T}, \qquad
P \leftarrow \Pi(MP^+M^\mathsf{T} + Q)\Pi^\mathsf{T},
```

and for a knowledge error ``U = K(P + R)K^\mathsf{T}`` and ``P^+ = (I - BK)P(I -
BK)^\mathsf{T} + BKRK^\mathsf{T}B^\mathsf{T} + BWB^\mathsf{T}``. ``Q`` is the
covariance a white acceleration adds over one revolution. For the Gates model,
``W = \sigma_3^2 I + \sigma_2^2 U + \sigma_4^2(\operatorname{tr}U\,I - U) + (\sigma_1^2 -
\sigma_3^2)\mathbb{E}[\hat{\mathbf{u}}\hat{\mathbf{u}}^\mathsf{T}]``. The last term
vanishes for an isotropic fixed part and is otherwise approximated by
``U/\operatorname{tr}U``.

**From covariance to ΔV.** Each ``\mathbf{u}_k`` is zero-mean Gaussian with covariance
``U_k``, so the mean annual ΔV is ``\sum_k \mathbb{E}|\mathbf{u}_k|``, exactly, with

```math
\mathbb{E}|\mathbf{u}| = \sqrt{2/\pi}\int_0^\infty \frac{1 - \prod_i (1 + \lambda_i s^2)^{-1/2}}{s^2}\,ds
```

(``\lambda_i`` the eigenvalues of ``U``). The integral follows from ``\sqrt{Q} =
(2\sqrt\pi)^{-1}\int_0^\infty(1 - e^{-tQ})t^{-3/2}dt`` and the moment generating
function of a sum of scaled chi-square variables. The annual sum is a sum of
correlated norms, so its 99th percentile has no closed form; it is taken from
runs of the linearized loop (`lincov_samples`). ``\mathbb{E}|\mathbf{u}|`` does not
add across error sources, but ``\mathbb{E}|\mathbf{u}|^2 = \operatorname{tr}U`` does,
because covariances from independent sources add. The budget by source reports
both.

**Desaturations.** An impulse ``\mathbf{d} \sim N(0, \sigma^2 I)`` at phase ``p``
after the maneuver adds ``\Phi(T, pT) B \mathbf{d}`` to the deviation at the next
apolune, so one revolution of them adds

```math
Q_d = \sigma^2 \sum_k \Phi(T, p_kT) B B^\mathsf{T} \Phi(T, p_kT)^\mathsf{T}
```

to ``Q``. The columns ``\Phi(T, pT)B`` agree with central differences of the
nonlinear flow to below 1e-6 for 1 mm/s impulses.

**Errors in solar radiation pressure as a bias.** In Monte Carlo the truth SRP
acceleration is the nominal one times ``(1 + \sigma_{cr} z_1)(1 + \sigma_{area}
z_{2,k})``, with ``z_1`` drawn once per run and ``z_{2,k}`` each revolution, and the
targeter models the nominal acceleration. To first order the error over
revolution ``k`` adds ``\mathbf{b}_k(\varepsilon + \eta_k)`` to the deviation at the
next apolune, with ``\varepsilon \sim N(0, \sigma_{cr}^2)`` held over the run,
``\eta_k \sim N(0, \sigma_{area}^2)``, and

```math
\mathbf{b}_k = \int_0^T \Phi(T, \tau)\,B\,\mathbf{a}_{srp}((k-1)T + \tau)\,d\tau ,
```

which changes with ``k`` as the Sun turns (computed as the central difference of
the flow with ``\pm\mathbf{a}_{srp}``, and checked against Simpson's rule to
1e-7). The constant ``\varepsilon`` correlates the revolutions, so its
cross-covariance ``\mathbf{c} = \operatorname{Cov}(\delta\mathbf{x}, \varepsilon)`` is
carried with ``P``: ``\mathbf{c}^+ = (I - BK)\mathbf{c}`` at the maneuver, then

```math
P \leftarrow \Pi\big(MP^+M^\mathsf{T} + M\mathbf{c}^+\mathbf{b}_k^\mathsf{T} + \mathbf{b}_k\mathbf{c}^{+\mathsf{T}}M^\mathsf{T}
  + (\sigma_{cr}^2 + \sigma_{area}^2)\mathbf{b}_k\mathbf{b}_k^\mathsf{T} + Q\big)\Pi^\mathsf{T}, \qquad
\mathbf{c} \leftarrow \Pi(M\mathbf{c}^+ + \sigma_{cr}^2\mathbf{b}_k).
```

The product ``\sigma_{cr}\sigma_{area}z_1z_{2,k}`` is second order and left out, and
so is the deterministic cost of the nominal SRP, which the reference orbit (a
CR3BP orbit) does not include. Davis et al.'s white process-noise equivalent
(above) gives 25 times less ΔV than this bias for their own error levels: a
coefficient error pushes the same way every revolution, and white noise does
not.

**What the linear model leaves out:** the minimum-maneuver threshold, the
fallback horizons and the orbit check, the nominal SRP, and everything that
grows with the size of the dispersion.

## Maneuver placement and cadence

The earlier studies maneuver at apolune every revolution. `MonteCarloSetup`'s
`phase` ``\varphi`` and `cadence` ``n`` move the maneuver to ``\varphi T`` after the
spacecraft's own apolune crossing and make it every ``n``-th revolution. With
``\varphi = 0`` and ``n = 1`` the trial is the apolune loop above, sample for
sample: twelve trials (injected truth and knowledge errors with SRP and
desaturations, and the EKF under three tracking schedules) were pinned before
the change and are reproduced bit for bit.

**Timing.** The trial still runs revolution by revolution from one apolune
crossing ``t_a`` to the next. The maneuver is at the fixed time ``t_a +
\varphi T``, not at a plane crossing, so its dispersion is the deviation from
the reference at that time. Davis et al. (2022) give the place of the burn as a
true anomaly; `true_anomaly` gives the reference's osculating true anomaly
about the Moon, from the state moved to the Moon's centre and to inertial axes
(``\mathbf{v} + \hat{\mathbf{z}}\times\mathbf{r}``) with the Moon's
gravitational parameter ``\mu``. It is 180° at apolune and 0° at perilune, and
it changes slowly near apolune: a quarter period on, it is within 20° of 180°.

**Targeting horizon.** From ``\varphi`` the next perilune crossing is
``(\tfrac12 - \varphi)T`` away for ``\varphi \le \tfrac12`` and ``(\tfrac32 -
\varphi)T`` after perilune. x-axis crossing control targets the one six
revolutions later: ``h = 6.5 - \varphi`` or ``7.5 - \varphi``
(`perilune_horizon`), with fallbacks two, four and six revolutions shorter
(`xaxis_for_phase`). The orbit check that rejects spurious roots then expects
its first crossing at ``(hT \bmod T/2)`` rather than ``T/2``, and the target on
the perilune side. A targeter whose horizon does not land on a perilune
crossing from the given phase is refused.

**Desaturations.** The three impulses around perilune stay at 0.48, 0.50 and
0.52 of the period after the crossing. The one Davis et al. place "near apolune
prior to OM burns" keeps its lead of 0.02 of a period on the maneuver: it moves
to ``\varphi - 0.02`` (mod 1). All four are applied every revolution, with or
without a maneuver.

**Tracking.** Passes are timed from the apolune crossing, with two exclusions: no
samples within the data cutoff (24 h, as in Newman and Davis) before a planned
maneuver, and optionally none within a gap around perilune. The three-pass
schedule keeps its two passes around perilune and puts the third in the eight
hours before the cutoff. Continuous tracking runs all revolution apart from the
cutoff. Maneuver epochs for the cutoff are the nominal ones, ``\varphi T`` after
this crossing and the next. Samples between 0.9 of a period and the crossing
are processed with the desaturations due there.

**Linear map from one maneuver to the next.** With the dispersion taken at the
maneuver epoch, one revolution maps it to the next crossing, projects it onto
the crossing plane, and carries it on to the next maneuver:

```math
M_1 = \Phi(\varphi T, 0)\,\Pi_0\,\Phi(T, \varphi T), \qquad M = M_1^{\,n}.
```

An impulse at phase ``p`` adds ``\Phi(\varphi T, 0)\Pi_0\Phi(T, pT)B\mathbf{d}`` if it
comes after the maneuver and ``\Phi(\varphi T, pT)B\mathbf{d}`` if before the next,
so one revolution of them adds ``Q_1``, and ``n`` revolutions ``Q = \sum_{k=0}^{n-1}
M_1^k Q_1 M_1^{k\mathsf{T}}``. The recursion of the previous section then runs with
``\Pi = I``, this ``M`` and ``Q``, the gain linearized at ``\varphi T``, one step per
maneuver, and the insertion dispersion carried to the first maneuver by
``\Phi(\varphi T, 0)``. At ``\varphi = 0``, ``M_1 = \Pi_0\Phi(T, 0)``, the
crossing-to-crossing map. ``M_1`` agrees with central differences of the
nonlinear flow (to the crossing, then ``\varphi T`` on) to 4e-8 at ``\varphi = 0.3``.
The SRP bias input is not carried over; the placement study has no SRP.

**Near perilune** the x-velocity at the target crossing becomes nearly
insensitive to an impulse: ``|\mathbf{g}_u|`` is small, so the minimum-norm
correction ``K = \mathbf{g}_u\mathbf{g}^\mathsf{T}/|\mathbf{g}_u|^2`` is large.
For a maneuver at perilune itself, a deviation of 0.4 km asks for 16 mm/s, and
the Monte Carlo loop fails in targeting. Floquet-mode control, which cancels
the unstable mode instead, has the same peak in the linear map, so the high
cost is not specific to this targeter. Whether a targeter that also holds the
perilune time, as Davis et al. (2022) use, avoids it is not tested here.

**Filter covariance by phase.** To run the linear map with the filter's
knowledge, a short survey (100 trials of 12 revolutions per phase and tracking
schedule) gives the EKF's average covariance at the maneuver, over maneuvers 3
to 12. It enters the recursion as a knowledge error of that covariance
("matched"); the covariance at apolune held at every phase is the "constant"
case. Matched against constant separates "knowledge is worse at this phase"
from "this phase amplifies the same error"; the filter against matched
injection is what independent draws of the same covariance leave out.

## Sensitivity analysis

**Sobol indices.** For a model ``f`` of independent inputs ``x_1, \dots, x_d``,
uniform on ``[0, 1]`` after a change of variable, the first-order index
``S_i = \operatorname{Var}(\mathbb{E}[f \mid x_i])/\operatorname{Var} f`` is the share of the
variance explained by ``x_i`` alone, and the total index ``S_{T,i} = \mathbb{E}[\operatorname{Var}(f
\mid x_{\sim i})]/\operatorname{Var} f`` includes every interaction of ``x_i``. ``S_{T,i} -
S_i`` measures those interactions, and ``\sum_i S_i \le 1``. With independent
``N \times d`` samples ``A`` and ``B``, and ``A_B^{(i)}`` equal to ``A`` with column ``i`` from
``B`` (first order: Saltelli et al., CPC 181, 2010; total: Jansen, CPC 117,
1999):

```math
S_i \approx \frac{1}{NV}\sum_j f(B)_j\big(f(A_B^{(i)})_j - f(A)_j\big), \qquad
S_{T,i} \approx \frac{1}{2NV}\sum_j \big(f(A)_j - f(A_B^{(i)})_j\big)^2 ,
```

with ``V`` the variance of the ``2N`` values ``f(A), f(B)``. Intervals are percentile
bootstraps over the ``N`` rows. The samples are pseudo-random rather than a
low-discrepancy sequence, so that the bootstrap is valid. On the test
function of Ishigami and Homma (1990), with ``a = 7`` and ``b = 0.1``, and ``N = 20\,000``, all six analytic indices lie
inside the 99% intervals (test).

**Polynomial chaos cross-check.** A least-squares fit of ``f`` in products of
Legendre polynomials orthonormal on ``[0, 1]``, of total degree ``p``, gives the
indices from its coefficients: the variance is ``\sum_{\alpha \ne 0} c_\alpha^2``,
``S_i`` sums the terms in ``x_i`` alone and ``S_{T,i}`` all terms containing ``x_i``
(Sudret, RESS 93, 2008). The leave-one-out error, from the hat matrix, says
whether the expansion represents the model. On Ishigami a degree-12 fit to 3000
points gives the indices to 0.01.

**What is varied.** The error levels only, each log-uniform over a range that
spans the published sets; burn placement and cadence are design choices and are
studied as cost maps instead. The indices answer "which error level, within
these ranges, the cost depends on", and they change with the ranges, which are
an assumption. The model is the linear covariance analysis: the mean exactly,
and the 99th percentile from runs of the linearized loop with the same random
numbers at every point, so that it is a smooth function of the levels. A
Monte Carlo run at the corner of the ranges where every error is largest
checks that the linear model holds over the whole box.

## Second-order moments of a propagated dispersion

To second order the flow maps a deviation as ``\mathbf{y} = \Phi\mathbf{x} +
\tfrac12\Psi(\mathbf{x},\mathbf{x})``, with ``\Psi_{ijk} = \partial^2 y_i/\partial x_j\partial
x_k`` integrated along the reference (LiouvilleMixtures.jl, `propagate_tensors`).
For ``\mathbf{x} \sim N(0, P)`` the odd moments vanish and Isserlis' theorem gives

```math
\mathbb{E}\,y_i = \tfrac12\sum_{jk}\Psi_{ijk}P_{jk}, \qquad
\operatorname{Cov}(y_i, y_j) = (\Phi P\Phi^\mathsf{T})_{ij} + \tfrac12\operatorname{tr}(\Psi_i P\Psi_j P),
```

because ``\operatorname{Cov}(\mathbf{x}^\mathsf{T}A\mathbf{x}, \mathbf{x}^\mathsf{T}B\mathbf{x}) =
2\operatorname{tr}(APBP)`` for symmetric ``A, B``. The correction to the covariance
is positive semidefinite, so at second order the spread can only grow. A Monte
Carlo spread smaller than the linear one is therefore a higher-order effect that
the second-order prediction cannot capture.
