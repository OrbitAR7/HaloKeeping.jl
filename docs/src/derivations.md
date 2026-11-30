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
