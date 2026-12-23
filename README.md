# Spatial Repetitive Learning Control for Path Following on Unknown Terrain

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25558949.svg)](https://doi.org/10.5281/zenodo.25558949)

Code, data and interactive web app for the paper

> D. Carnevale, L. Consolini, M. Laurini, G. Manca, C. M. Verrelli,
> *Spatial Repetitive Learning Control for Path Following on Unknown Terrain*,
> submitted to Systems & Control Letters, 2026.

Archived on Zenodo: [doi:10.5281/zenodo.25558949](https://doi.org/10.5281/zenodo.25558949) (release 1.0).

**▶ [Open the interactive web app](https://lucaconc.github.io/spatial-rlc-rover/)** —
three rovers on unknown terrain (spatial memory, time memory, feedback only), live checks of the theorem's
conditions, 3D view and VR. Runs in the browser, nothing to install.

A car-like rover drives repeatedly along a closed path over an unknown terrain, with an arbitrary speed
profile that may change from lap to lap. Written in the arc length of the path, the lateral dynamics do not
depend on the speed, and the terrain enters through an unknown state-dependent gain and drift. The controller
combines a fixed linear feedback, a nominal inversion that uses only the path geometry, and the saturated
repetitive learning law of Dixon et al. with a memory indexed by **arc length** instead of time.

This repository contains the code that reproduces every simulation result, table entry and result figure of
the paper, and the browser app used to explore the method interactively. The paper itself is not included.

## Quick start

```bash
python3 -m pip install -r requirements.txt
./reproduce.sh            # simulations, tables, constants, result figures (about 6 min on 2 CPUs)
```

Outputs:

| file | content | paper |
|---|---|---|
| `results/tables.md` | RMS lateral error per lap, learning error, improvement factors, lap times, time memory with T = T*, 60-lap discretization study, steering and heading bounds | Table 3, Section 6.2, Section 6.3 |
| `results/constants.txt` | constants of Theorem 5.3 (b bounds, constant Lyapunov matrix, q0, L_b, l_w, margin q_K, admissible initial set) and terrain statistics | Section 6.1, Section 6.3 |
| `results/figures/fig_traj.pdf` | first lap on the sinusoidal terrain and d along laps 2 and 30 | Figure 4 |
| `results/figures/fig_sp_delta.pdf` | memory in lap 30, \|d\| over the first laps, speed profiles | Figure 5 |
| `results/figures/fig_terrains.pdf` | non-sinusoidal terrains and RMS of d per lap | Figure 6 |
| `results/figures/fig_sp_rms.pdf` | RMS of d and of the learning error per lap on the sinusoid (not in the paper) | |
| `results/*.npz`, `*.log` | raw trajectories (not under version control) | |

The figures need a LaTeX installation (Matplotlib `text.usetex`, with `cm-super` and `mathptmx`) and
`pdftoppm` (poppler).
The simulations need only NumPy and SciPy.

## Repository layout

```
code/
  model.py               terrain z = H(x,y) (sinusoid, random field, real DEM fits) and rover model
  spatial.py             path geometry (ellipse), projection, tubular coordinates, b, eta, a*(s)
  simulate_spatial.py    closed-loop simulation: feedback only, time memory, spatial memory
  spatial_metrics.py     per-lap RMS values with respect to the arc length
  spatial_constants.py   constants of Theorem 5.3 (sampled estimates of L_b and l_w)
  terrain_stats.py       slope bound g_bar and max |a*| for each terrain
  make_terrain_grids.py  height maps for Figure 6
  make_tables.py         all numbers of Section 6 -> results/tables.md
  make_figures.py        result figures of the paper (Figures 4, 5 and 6)
  geo.json               cosine-series fits of the real terrains (see terrain_data/)
scripts/
  run_simulations.sh     the 30 simulation runs of Section 6 (incl. T = T* and the 60-lap discretization study)
  run_constants.sh       constants and terrain statistics
terrain_data/            elevation data and the fitting script that produces geo.json
docs/index.html          interactive web app (single file, served by GitHub Pages)
```

## Running individual simulations

From `code/`:

```bash
# MODE  SPEED  LAPS  OUT  d0  psi0  gamma  [dt]
# gamma is the learning gain, denoted mu in the paper.
# Optional environment variables: RLC_TPER (period of the time memory, default L/1.5 s), RLC_DS (memory grid spacing, default 0.01 m)
RLC_K1=0.5625 RLC_K2=1.5 RLC_P2=0.75 RLC_P3=2 python3 simulate_spatial.py spatial vary 30 ../results/test.npz 0.25 0.02 0.5
```

* `MODE`: `spatial` (memory indexed by arc length), `time` (memory indexed by time, period L/1.5 s), `none` (feedback only).
* `SPEED`: `const` (1.5 m/s) or `vary` (1.5 + 0.5 sin(2 pi t / 27.3) m/s, a different profile at every lap).
* Environment variables: `RLC_K1`, `RLC_K2` (feedback gains), `RLC_P2`, `RLC_P3` (output weights; default from the
  Lyapunov equation with Q = I), `RLC_M` (saturation level), `RLC_TERRAIN` (`sine`, `rand<seed>`, `geo<i>`),
  `RLC_AH` (amplitude of the sinusoidal terrain), `RLC_TDET` (number of cosine modes of non-sinusoidal terrains).

The simulation integrates the full rover model (kinematic car on the surface, no slip) in time with RK4
(step 5 ms); the controller projects the measured pose on the path at every step and reads and writes the
spatial memory on a 1 cm grid of the arc length.

Main settings of the paper: ellipse 6 m x 4 m (L = 31.73 m), wheelbase 0.5 m,
terrain H = 0.3 sin(0.6 x) cos(0.5 y) m, d(0) = 0.25 m, psi(0) = 0.02 rad at s = 0, the point (6, 0),
M = 0.05 m^-1 (0.2 m^-1 on the two real terrains).

The paper writes the controller in backstepping form, alpha = -k2 e + delta, e = d' + k1 d,
delta(s) = sat_M(delta(s - L)) - mu e(s), with k1 = 0.375 1/m, k2 = 1.5 1/m and mu = 1 (0.5 and 2.5 in Table 4).
The simulation code uses the equivalent form alpha = -K1 d - K2 d' + delta, delta = sat_M(delta(s - L)) - gamma (p2 d + p3 d'),
with K1 = k1 k2 = 0.5625 m^-2, K2 = k2 = 1.5 m^-1, (p2, p3) = (0.75, 2) = 2 (k1, 1) and gamma = mu/2 = 0.5
(0.25 and 1.25 for mu = 0.5 and 2.5): the two forms give the same closed loop.
The matched-gain baseline (gain k2 + mu = 2.5 1/m) uses K1 = 0.9375 m^-2, K2 = 2.5 m^-1.

## Expected results

Lap-30 RMS lateral error (m), varying speed unless stated:

| terrain | feedback | matched feedback | time memory | spatial memory |
|---|---|---|---|---|
| sinusoid, constant speed | 3.69e-3 | 2.23e-3 | 1.86e-4 | 2.39e-5 |
| sinusoid | 3.69e-3 | 2.23e-3 | 2.59e-3 | 4.16e-5 |
| random | 5.28e-3 | 3.25e-3 | 3.07e-3 | 3.43e-5 |
| Maunga Whau | 2.06e-2 | 1.25e-2 | 1.09e-2 | 6.20e-5 |
| Cumberland Mountains | 1.63e-2 | 1.01e-2 | 1.04e-2 | 1.22e-4 |

Constants (sinusoid, region Omega_r = {V(xi) <= r^2}, r = 0.4, so |d| <= 1.07 m): b in [0.984, 1.032],
a_bar <= a_bar_max = 0.046 m^-1 (Proposition 5.4), c_min = k1/k2 = 0.25, q0 = 2 min(k1, b_lo k2 - k1) = 0.75, kappa = 2.87,
L_b ~ 0.032, l_phi ~ 0.021, margin q_K ~ 0.50, 0.45, 0.28 (mu = 0.5, 1, 2.5); sqrt(V(xi(0))) = 0.146;
sqrt of the left side of (eq:roa) with delta_0 = 0: 0.151, 0.149, 0.147, and of the a priori condition (eq:roa_known):
0.398, 0.300, 0.221, all below r = 0.4. L_b and l_phi are sampled estimates (random samples of Omega_r with a fixed seed),
not certified bounds.

Time memory with the exact period T* = 21.18 s at constant speed: 2.8e-5 m in lap 30. Discretization study (60 laps, varying
speed): the error settles at about 3.2e-5 m with step 5 ms and about 1.8e-5 m with step 2.5 ms; halving the memory grid
spacing does not change it; at constant speed it keeps decreasing (8.7e-6 m in lap 60).

The results are deterministic (fixed seeds); different NumPy/SciPy versions or platforms may change the
last digit.

## Web app

`docs/index.html` is a single self-contained page: open it in any modern browser (it loads three.js from
cdnjs). It simulates the same model and controller in JavaScript and shows three rovers driving
simultaneously, with the spatial memory, with the time memory and with the feedback alone.

* Presets, including **Paper setup** (the sinusoidal terrain and the gains of the paper).
* Paths: ellipse, circle, peanut, five-lobed flower, figure eight, random smooth loop.
* Terrains: sinusoidal waves, random elevation, and fits of four real places (Maunga Whau, Mount St. Helens,
  Cumberland Mountains, Coast Mountains), at three resolutions.
* Speed profiles: constant, sinusoidal, irregular; all gains, learning gain, saturation and initial condition adjustable.
* The controller is written in the notation of the paper: alpha = -k2 e + delta(s), e = d' + k1 d,
  delta(s) = sat_M(delta(s - L)) - mu e(s); the Paper setup uses k1 = 0.375 1/m, k2 = 1.5 1/m, mu = 1.
* Plots of the lateral error per lap and of the memory against a*(s), the constants of Theorem 5.3 for the current
  settings, a 3D view with follow camera, and a replay bar with play button and replay speed.
* The 3D view shows the steering of the front wheels (Ackermann geometry, with an optional magnification of the
  angle and a steering arrow on the ground) and the rolling of the wheels, with a live readout of the steering angles.
* Virtual reality: on a WebXR headset (for example Meta Quest Browser) **Enter VR** opens an immersive session;
  the controller trigger switches between a tabletop model, standing at the edge of the terrain, and riding behind
  the rover. On phones without WebXR, **VR viewer** gives side-by-side stereo for a Cardboard-type viewer, with
  head tracking from the motion sensors. Both need the page to be served over HTTPS, as GitHub Pages does.

To publish it with GitHub Pages: Settings, Pages, Source "Deploy from a branch", branch `main`, folder `/docs`.
The app is then at `https://<user>.github.io/<repository>/`; for this repository, https://lucaconc.github.io/spatial-rlc-rover/.

## How the code was produced

The code in this repository (simulations, scripts, figure and table generation) and the web app in `docs/`
were generated with Claude, an AI model by Anthropic, under the direction of the authors.

## License

Code: MIT (see `LICENSE`). Elevation data: see `terrain_data/README.md`.
