## Navigation knowledge at the burn by phase

The EKF's knowledge of the state at the maneuver as a function of the burn
phase, for four tracking schedules (DSN range and range rate as in Newman and
Davis, AAS 23-114; passes tied to the orbit, data cutoff before each maneuver).
Gateway baseline otherwise, x-axis crossing control. 100 trials of
12 revolutions per phase and schedule, maneuvers 3 to
12 of each (the first sees the insertion error). The filter's
average 1σ per axis, and the RMS of its actual errors.

| tracking | φ | TA (°) | failed | position 1σ (km) | velocity 1σ (mm/s) | velocity RMS (mm/s) |
|---|---|---|---|---|---|---|
| continuous, 24 h cutoff | 0.00 | 180.0 | 0 | 0.050 | 3.34 | 3.39 |
| continuous, 24 h cutoff | 0.05 | 182.3 | 0 | 0.049 | 3.34 | 3.46 |
| continuous, 24 h cutoff | 0.10 | 184.7 | 0 | 0.049 | 3.34 | 3.36 |
| continuous, 24 h cutoff | 0.15 | 187.3 | 0 | 0.049 | 3.34 | 3.36 |
| continuous, 24 h cutoff | 0.20 | 190.1 | 0 | 0.049 | 3.34 | 3.39 |
| continuous, 24 h cutoff | 0.25 | 193.4 | 0 | 0.049 | 3.34 | 3.33 |
| continuous, 24 h cutoff | 0.30 | 197.1 | 0 | 0.049 | 3.34 | 3.36 |
| continuous, 24 h cutoff | 0.35 | 201.7 | 0 | 0.049 | 3.34 | 3.33 |
| continuous, 24 h cutoff | 0.40 | 208.1 | 0 | 0.051 | 3.35 | 3.28 |
| continuous, 24 h cutoff | 0.60 | 151.9 | 0 | 0.558 | 11.40 | 11.18 |
| continuous, 24 h cutoff | 0.65 | 158.3 | 0 | 0.716 | 11.36 | 10.83 |
| continuous, 24 h cutoff | 0.70 | 162.9 | 0 | 0.182 | 3.85 | 3.80 |
| continuous, 24 h cutoff | 0.75 | 166.6 | 0 | 0.127 | 3.50 | 3.54 |
| continuous, 24 h cutoff | 0.80 | 169.9 | 0 | 0.083 | 3.38 | 3.44 |
| continuous, 24 h cutoff | 0.85 | 172.7 | 0 | 0.063 | 3.35 | 3.34 |
| continuous, 4 h cutoff | 0.00 | 180.0 | 0 | 0.043 | 3.34 | 3.33 |
| continuous, 4 h cutoff | 0.05 | 182.3 | 0 | 0.043 | 3.34 | 3.35 |
| continuous, 4 h cutoff | 0.10 | 184.7 | 0 | 0.043 | 3.34 | 3.37 |
| continuous, 4 h cutoff | 0.15 | 187.3 | 0 | 0.043 | 3.34 | 3.29 |
| continuous, 4 h cutoff | 0.20 | 190.1 | 0 | 0.043 | 3.34 | 3.34 |
| continuous, 4 h cutoff | 0.25 | 193.4 | 0 | 0.043 | 3.34 | 3.34 |
| continuous, 4 h cutoff | 0.30 | 197.1 | 0 | 0.043 | 3.34 | 3.41 |
| continuous, 4 h cutoff | 0.35 | 201.7 | 0 | 0.043 | 3.34 | 3.42 |
| continuous, 4 h cutoff | 0.40 | 208.1 | 0 | 0.043 | 3.34 | 3.36 |
| continuous, 4 h cutoff | 0.60 | 151.9 | 0 | 0.075 | 3.54 | 3.46 |
| continuous, 4 h cutoff | 0.65 | 158.3 | 0 | 0.061 | 3.39 | 3.37 |
| continuous, 4 h cutoff | 0.70 | 162.9 | 0 | 0.051 | 3.36 | 3.36 |
| continuous, 4 h cutoff | 0.75 | 166.6 | 0 | 0.045 | 3.34 | 3.44 |
| continuous, 4 h cutoff | 0.80 | 169.9 | 0 | 0.043 | 3.34 | 3.32 |
| continuous, 4 h cutoff | 0.85 | 172.7 | 0 | 0.043 | 3.34 | 3.30 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.00 | 180.0 | 0 | 0.083 | 3.37 | 3.34 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.05 | 182.3 | 0 | 0.075 | 3.36 | 3.32 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.10 | 184.7 | 0 | 0.071 | 3.35 | 3.29 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.15 | 187.3 | 0 | 0.069 | 3.35 | 3.37 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.20 | 190.1 | 0 | 0.067 | 3.35 | 3.35 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.25 | 193.4 | 0 | 0.065 | 3.35 | 3.41 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.30 | 197.1 | 0 | 0.064 | 3.35 | 3.35 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.35 | 201.7 | 0 | 0.063 | 3.35 | 3.38 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.40 | 208.1 | 0 | 0.065 | 3.37 | 3.38 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.60 | 151.9 | 0 | 0.559 | 11.41 | 11.63 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.65 | 158.3 | 0 | 0.846 | 12.37 | 12.58 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.70 | 162.9 | 0 | 1.161 | 13.47 | 13.32 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.75 | 166.6 | 0 | 1.506 | 14.70 | 15.13 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.80 | 169.9 | 0 | 1.884 | 16.06 | 15.94 |
| continuous, 24 h cutoff, none within 24 h of perilune | 0.85 | 172.7 | 0 | 0.163 | 3.51 | 3.45 |
| three 8-hour passes, 24 h cutoff | 0.00 | 180.0 | 0 | 0.131 | 3.46 | 3.43 |
| three 8-hour passes, 24 h cutoff | 0.05 | 182.3 | 0 | 0.139 | 3.46 | 3.40 |
| three 8-hour passes, 24 h cutoff | 0.10 | 184.7 | 0 | 0.144 | 3.46 | 3.42 |
| three 8-hour passes, 24 h cutoff | 0.15 | 187.3 | 0 | 0.144 | 3.44 | 3.45 |
| three 8-hour passes, 24 h cutoff | 0.20 | 190.1 | 0 | 0.143 | 3.43 | 3.40 |
| three 8-hour passes, 24 h cutoff | 0.25 | 193.4 | 0 | 0.151 | 3.44 | 3.42 |
| three 8-hour passes, 24 h cutoff | 0.30 | 197.1 | 0 | 0.155 | 3.46 | 3.44 |
| three 8-hour passes, 24 h cutoff | 0.35 | 201.7 | 0 | 0.169 | 3.53 | 3.50 |
| three 8-hour passes, 24 h cutoff | 0.40 | 208.1 | 0 | 0.191 | 3.76 | 3.75 |
| three 8-hour passes, 24 h cutoff | 0.60 | 151.9 | 0 | 0.559 | 11.41 | 11.25 |
| three 8-hour passes, 24 h cutoff | 0.65 | 158.3 | 0 | 0.753 | 11.63 | 11.70 |
| three 8-hour passes, 24 h cutoff | 0.70 | 162.9 | 0 | 0.197 | 3.91 | 3.85 |
| three 8-hour passes, 24 h cutoff | 0.75 | 166.6 | 0 | 0.240 | 4.00 | 3.98 |
| three 8-hour passes, 24 h cutoff | 0.80 | 169.9 | 0 | 0.172 | 3.70 | 3.75 |
| three 8-hour passes, 24 h cutoff | 0.85 | 172.7 | 0 | 0.160 | 3.58 | 3.67 |

*commit 41aaa5f; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-100 per phase and schedule; run time 693 s for 6000 trials run now, 0 more loaded from checkpoints; 2026-12-17 15:00*

