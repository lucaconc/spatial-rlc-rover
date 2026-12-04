"""Numbers of Section 6 of the paper, computed from the simulation results (RMS with respect to the arc length).

    python3 make_tables.py            -> prints the tables and writes <results>/tables.md
"""
import os, numpy as np
from spatial_metrics import lapstats
from spatial import LPATH
RES = os.environ.get('RLC_RESULTS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results'))
def L(name): return lapstats(os.path.join(RES, name + '.npz'))
out = []
def p(s=''): print(s); out.append(s)
e = lambda x: f'{x:.2e}'

p('## Table 3 - sinusoidal terrain: RMS of d over laps 1, 2, 10, 30 [m] and RMS of delta - a* in lap 30 [1/m]')
p('| memory | speed | lap 1 | lap 2 | lap 10 | lap 30 | delta - a*, lap 30 |'); p('|---|---|---|---|---|---|---|')
rows = [('none', 'c', 'S_n_c'), ('none', 'v', 'S_n_v'), ('matched', 'c', 'MF_sine_const'), ('matched', 'v', 'MF_sine_vary'),
        ('time', 'c', 'S_t_c'), ('time', 'v', 'S_t_v'), ('spatial', 'c', 'S_sp_c'), ('spatial', 'v', 'S_sp_v'),
        ('spatial, gamma = 0.25', 'v', 'S_sp_v_g1'), ('spatial, gamma = 1.25', 'v', 'S_sp_v_g5'),
        ('spatial, on path', 'v', 'S_sp_v_on'), ('spatial, step 2.5 ms', 'v', 'S_sp_v_dt')]
for m, sp, f in rows:
    A = L(f); p(f'| {m} | {sp} | ' + ' | '.join(e(A[i, 0]) for i in (0, 1, 9, 29)) + f' | {e(A[29, 1])} |')

p(); p('## Section 6.3 - non-sinusoidal terrains, varying speed: RMS of d in lap 30 [m]')
p('| terrain | none | matched | time | spatial | matched / spatial |'); p('|---|---|---|---|---|---|')
for t, nm in (('rand7', 'random'), ('geo0', 'Maunga Whau'), ('geo2', 'Cumberland Mountains')):
    v = {k: L(f'R_{t}_{k}')[29, 0] for k in ('none', 'time', 'spatial')}; v['matched'] = L(f'MF_{t}_vary')[29, 0]
    p(f'| {nm} | ' + ' | '.join(e(v[k]) for k in ('none', 'matched', 'time', 'spatial')) + f' | {v["matched"]/v["spatial"]:.1f} |')

p(); p('## Other quantities quoted in the text')
A = L('S_sp_c'); B = L('S_sp_v')
p(f'- spatial memory, lap 30, constant speed: factor {L("S_n_c")[29,0]/A[29,0]:.0f} vs feedback, {L("MF_sine_const")[29,0]/A[29,0]:.0f} vs matched feedback; varying speed: {L("MF_sine_vary")[29,0]/B[29,0]:.1f} vs matched')
p(f'- lap times at varying speed: {L("S_n_v")[1:,3].min():.1f} .. {L("S_n_v")[1:,3].max():.1f} s; time memory period T = L/1.5 = {LPATH/1.5:.2f} s, lap time at constant speed {L("S_n_c")[29,3]:.2f} s')
from model import grad
from spatial import phi_of_s, gam, gam1
ss = np.linspace(0, LPATH, 20001)
p0 = np.array([grad(*gam(phi_of_s(s))) @ (gam1(phi_of_s(s))/np.linalg.norm(gam1(phi_of_s(s)))) for s in ss])
p(f'- correct period on the path at v = 1.5 m/s: T* = int sqrt(1 + p0^2) ds / v = {(getattr(np, "trapezoid", None) or np.trapz)(np.sqrt(1 + p0**2), ss)/1.5:.2f} s (vs L/v = {LPATH/1.5:.2f} s)')
C = np.load(os.path.join(RES, 'S_sp_c.npz')); V = np.load(os.path.join(RES, 'S_sp_v.npz'))
sc = np.interp(V['stot'], C['stot'], C['d']); p(f'- max |d_vary(s) - d_const(s)| over 30 laps: {np.abs(V["d"] - sc).max():.2e} m')
p(f'- time memory with T = T* (RLC_TPER), constant speed: RMS of d in lap 30 = {e(L("S_t_c_star")[29,0])} m (spatial memory: {e(A[29,0])} m)')
p('- discretization study, 60 laps, RMS of d in laps 40 / 50 / 60 [m]:')
for nm, lab in (('D_sp_c', 'constant speed, step 5 ms, grid 1 cm'), ('D_sp_v', 'varying speed, step 5 ms, grid 1 cm'),
                ('D_sp_v_dt', 'varying speed, step 2.5 ms, grid 1 cm'), ('D_sp_v_ds', 'varying speed, step 5 ms, grid 0.5 cm'),
                ('D_sp_v_both', 'varying speed, step 2.5 ms, grid 0.5 cm')):
    Dd = L(nm); p(f'    {lab}: ' + ' / '.join(e(Dd[i, 0]) for i in (39, 49, 59)))
def mx(names, key): return max(np.abs(np.load(os.path.join(RES, n + '.npz'))[key]).max() for n in names)
sine = [f[2] for f in rows]; real = [f'R_{t}_{k}' for t in ('rand7', 'geo0', 'geo2') for k in ('none', 'time', 'spatial')] + [f'MF_{t}_vary' for t in ('rand7', 'geo0', 'geo2')]
p(f'- sinusoidal terrain: max |sigma| = {mx(sine, "sigma"):.3f} rad, max |psi| = {mx(sine, "psi"):.3f} rad; other terrains: {mx(real, "sigma"):.3f} rad, {mx(real, "psi"):.3f} rad')
open(os.path.join(RES, 'tables.md'), 'w').write('\n'.join(out) + '\n')
