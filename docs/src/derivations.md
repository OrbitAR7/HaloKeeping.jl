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
