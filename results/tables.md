## Table 3 - sinusoidal terrain: RMS of d over laps 1, 2, 10, 30 [m] and RMS of delta - a* in lap 30 [1/m]
| memory | speed | lap 1 | lap 2 | lap 10 | lap 30 | delta - a*, lap 30 |
|---|---|---|---|---|---|---|
| none | c | 5.99e-02 | 3.69e-03 | 3.69e-03 | 3.69e-03 | 5.07e-03 |
| none | v | 5.99e-02 | 3.69e-03 | 3.70e-03 | 3.69e-03 | 5.07e-03 |
| matched | c | 5.66e-02 | 2.23e-03 | 2.23e-03 | 2.23e-03 | 5.07e-03 |
| matched | v | 5.66e-02 | 2.22e-03 | 2.23e-03 | 2.23e-03 | 5.07e-03 |
| time | c | 5.66e-02 | 2.56e-03 | 1.90e-04 | 1.86e-04 | 1.75e-03 |
| time | v | 5.66e-02 | 2.12e-03 | 2.46e-03 | 2.59e-03 | 4.35e-03 |
| spatial | c | 5.66e-02 | 2.68e-03 | 1.52e-04 | 2.39e-05 | 1.47e-03 |
| spatial | v | 5.66e-02 | 2.68e-03 | 1.51e-04 | 4.16e-05 | 1.48e-03 |
| spatial, gamma = 0.25 | v | 5.79e-02 | 3.08e-03 | 4.62e-04 | 6.73e-05 | 1.85e-03 |
| spatial, gamma = 1.25 | v | 5.48e-02 | 1.74e-03 | 3.55e-05 | 2.30e-05 | 1.06e-03 |
| spatial, on path | v | 2.23e-03 | 1.34e-03 | 5.56e-05 | 3.35e-05 | 2.00e-04 |
| spatial, step 2.5 ms | v | 5.65e-02 | 2.69e-03 | 1.50e-04 | 2.85e-05 | 1.47e-03 |

## Section 6.3 - non-sinusoidal terrains, varying speed: RMS of d in lap 30 [m]
| terrain | none | matched | time | spatial | matched / spatial |
|---|---|---|---|---|---|
| random | 5.28e-03 | 3.25e-03 | 3.07e-03 | 3.43e-05 | 94.6 |
| Maunga Whau | 2.06e-02 | 1.25e-02 | 1.09e-02 | 6.20e-05 | 201.1 |
| Cumberland Mountains | 1.63e-02 | 1.01e-02 | 1.04e-02 | 1.22e-04 | 82.6 |

## Other quantities quoted in the text
- spatial memory, lap 30, constant speed: factor 155 vs feedback, 93 vs matched feedback; varying speed: 53.6 vs matched
- lap times at varying speed: 18.8 .. 22.6 s; time memory period T = L/1.5 = 21.15 s, lap time at constant speed 21.16 s
- correct period on the path at v = 1.5 m/s: T* = int sqrt(1 + p0^2) ds / v = 21.18 s (vs L/v = 21.15 s)
- max |d_vary(s) - d_const(s)| over 30 laps: 9.45e-05 m
- time memory with T = T* (RLC_TPER), constant speed: RMS of d in lap 30 = 2.82e-05 m (spatial memory: 2.39e-05 m)
- discretization study, 60 laps, RMS of d in laps 40 / 50 / 60 [m]:
    constant speed, step 5 ms, grid 1 cm: 1.57e-05 / 1.13e-05 / 8.66e-06
    varying speed, step 5 ms, grid 1 cm: 3.13e-05 / 3.20e-05 / 3.26e-05
    varying speed, step 2.5 ms, grid 1 cm: 2.01e-05 / 1.83e-05 / 1.77e-05
    varying speed, step 5 ms, grid 0.5 cm: 3.13e-05 / 3.19e-05 / 3.26e-05
    varying speed, step 2.5 ms, grid 0.5 cm: 2.03e-05 / 1.84e-05 / 1.78e-05
- sinusoidal terrain: max |sigma| = 0.199 rad, max |psi| = 0.087 rad; other terrains: 0.234 rad, 0.085 rad
