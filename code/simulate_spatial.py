"""Path following on unknown terrain with spatial (arc-length indexed) or time-indexed repetitive learning.

Full rover model of model.py (kinematic car on z = H(x,y), no slip), integrated in time with RK4.
Lateral control in the arc-length domain:  alpha = F xi + delta,  kappa_g = (alpha - f0)/g0,  sigma = atan(l kappa_g),
xi = (d, d'),  d' = (1 - k d) tan(psi).
Memory:
  'spatial'  delta(s) = sat_M(delta(s - L)) - gamma B'P xi(s), table over a grid in s, read at the projected position
  'time'     delta(t) = sat_M(delta(t - T_nom)) - gamma B'P xi(t), T_nom = L / v_nom
  'none'     delta = 0 (feedback only)
Speed loop: w = vdes'(t) - 2 (v - vdes(t)), the speed profile is arbitrary (not learned).

Usage: python3 simulate_spatial.py MODE SPEED LAPS OUT.npz [d0] [psi0] [gamma] [dt]
  SPEED: 'const' (1.5 m/s) or 'vary' (1.5 + 0.5 sin(2 pi t / 27.3) m/s)
"""
import sys, numpy as np
from model import f, L as WB
from spatial import *

mode = sys.argv[1]; speed_mode = sys.argv[2]; laps = int(sys.argv[3]); out = sys.argv[4]
d0 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
psi0 = float(sys.argv[6]) if len(sys.argv) > 6 else 0.05
gam_ = float(sys.argv[7]) if len(sys.argv) > 7 else 2.0
dt = float(sys.argv[8]) if len(sys.argv) > 8 else 0.005
import os
k1, k2, M = float(os.environ.get("RLC_K1", "1.0")), float(os.environ.get("RLC_K2", "1.8")), float(os.environ.get("RLC_M", "0.05"))
p2 = float(os.environ.get('RLC_P2', 1/(2*k1))); p3 = float(os.environ.get('RLC_P3', (1 + 1/k1)/(2*k2)))   # default: P of A_c'P + P A_c = -I
VNOM = 1.5
def vdes(t):
    if speed_mode == 'const': return VNOM, 0.0
    return VNOM + 0.5*np.sin(2*np.pi*t/27.3), 0.5*2*np.pi/27.3*np.cos(2*np.pi*t/27.3)

ds = float(os.environ.get('RLC_DS', 0.01)); NS = int(round(LPATH/ds)); ds = LPATH/NS
memprev = np.zeros(NS); memcur = np.zeros(NS)
TNOM = float(os.environ.get('RLC_TPER', LPATH/VNOM)); NT = int(round(TNOM/dt)); tbuf = np.zeros(NT)
astar_grid = np.array([astar_of_s(i*ds) for i in range(NS)])

# initial state: offset d0 along the normal at s = 0, heading error psi0
ph = 0.0; X = gam(ph); g1 = gam1(ph); T0 = g1/np.linalg.norm(g1); N0 = np.array([-T0[1], T0[0]])
th0 = np.arctan2(T0[1], T0[0]) + psi0
z = np.array([*(X + d0*N0), th0, VNOM])
rec = {k: [] for k in ('t', 's', 'stot', 'd', 'psi', 'delta', 'astar', 'sigma', 'v', 'x', 'y')}
lap_d2 = np.zeros(laps); lap_dmax = np.zeros(laps); lap_smax = np.zeros(laps); lap_cnt = np.zeros(laps)
lap_time = np.zeros(laps); lap_s2 = np.zeros(laps)
stot = 0.0; s_prev = None; last_cell = None; t = 0.0; k = 0
while True:
    ph, s, d, psi, kk, kp, dp = path_coords(z[0], z[1], z[2], ph)
    if s_prev is not None:
        dsv = s - s_prev
        if dsv < -LPATH/2: dsv += LPATH
        if dsv > LPATH/2: dsv -= LPATH
        stot += dsv
    s_prev = s
    lap = int(np.floor(stot/LPATH))
    if lap >= laps: break
    xi = np.array([d, dp]); y = p2*d + p3*dp
    cell = int(s/ds) % NS
    if mode == 'spatial':
        i0 = int(np.floor(s/ds)) % NS; fr = s/ds - np.floor(s/ds)
        mprev = (1 - fr)*memprev[i0] + fr*memprev[(i0 + 1) % NS]
        delta = np.clip(mprev, -M, M) - gam_*y
        # write the grid points s_j = j ds crossed since the last step (forward motion), interpolating
        # linearly between the previous and the current sample, so that writing and reading use the same grid
        if last_cell is not None:
            j = last_cell; su = s if s >= s_last else s + LPATH      # unwrapped current position
            while j != cell:
                j = (j + 1) % NS
                sj = j*ds if j*ds > s_last else j*ds + LPATH
                if j == 0: memprev = memcur.copy()      # a lap of the memory is complete
                fr_ = (sj - s_last)/max(su - s_last, 1e-12)
                memcur[j] = d_last + fr_*(delta - d_last)
        last_cell = cell; s_last = s; d_last = delta
    elif mode == 'time':
        i = k % NT; delta = np.clip(tbuf[i], -M, M) - gam_*y; tbuf[i] = delta
    else:
        delta = 0.0
    alpha = -k1*d - k2*dp + delta
    f0, g0 = f0g0(d, dp, psi, kk, kp)
    kg = (alpha - f0)/g0; sg = np.arctan(WB*kg)
    vd, vdd = vdes(t); w = vdd - 2.0*(z[3] - vd)
    if lap >= 0:
        lap_d2[lap] += d*d; lap_cnt[lap] += 1; lap_dmax[lap] = max(lap_dmax[lap], abs(d))
        lap_smax[lap] = max(lap_smax[lap], abs(delta - astar_grid[cell])); lap_time[lap] += dt
        lap_s2[lap] += (delta - astar_grid[cell])**2
    if k % 4 == 0:
        for key, val in (('t', t), ('s', s), ('stot', stot), ('d', d), ('psi', psi), ('delta', delta),
                         ('astar', astar_grid[cell]), ('sigma', sg), ('v', z[3]), ('x', z[0]), ('y', z[1])):
            rec[key].append(val)
    u = (w, sg)
    k1v = f(z, u); k2v = f(z + dt/2*k1v, u); k3v = f(z + dt/2*k2v, u); k4v = f(z + dt*k3v, u)
    z = z + dt/6*(k1v + 2*k2v + 2*k3v + k4v)
    t += dt; k += 1
    if not np.all(np.isfinite(z)) or abs(d) > 2.5: print("failed at t =", t); break
rms = np.sqrt(lap_d2/np.maximum(lap_cnt, 1))
print(f"{mode} {speed_mode}: L = {LPATH:.2f} m, lap times {lap_time[0]:.1f}..{lap_time[-1]:.1f} s")
print("  RMS |d| per lap [m]:", " ".join(f"{x:.2e}" for x in rms))
srms = np.sqrt(lap_s2/np.maximum(lap_cnt, 1))
print("  max |delta - a*| per lap:", " ".join(f"{x:.2e}" for x in lap_smax))
print("  RMS |delta - a*| per lap:", " ".join(f"{x:.2e}" for x in srms))
np.savez(out, rms=rms, srms=srms, dmax=lap_dmax, smax=lap_smax, lap_time=lap_time, **{k: np.array(v) for k, v in rec.items()})
