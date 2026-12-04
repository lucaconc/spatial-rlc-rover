"""Result figures of the paper, written to the current directory (reproduce.sh uses results/figures):

    python3 make_figures.py [delta terrains traj rms]

fig_traj (Figure 5: top view of the first lap and d along laps 2 and 30), fig_sp_delta (Figure 6: memory in lap 30, |d| over the first laps, speed profiles), fig_terrains (Figure 7:
non-sinusoidal terrains and RMS of d per lap) and fig_sp_rms (per-lap RMS on the sinusoid, not in the paper)
read the simulation results in $RLC_RESULTS (default: ../results), produced by scripts/run_simulations.sh and
code/make_terrain_grids.py. Requires a LaTeX installation (text.usetex) and pdftoppm (poppler).
"""
import os
RES = os.path.abspath(os.environ.get('RLC_RESULTS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')))
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Arc, Polygon, Rectangle
from matplotlib.colors import LightSource, to_rgb
from mpl_toolkits.mplot3d.art3d import Line3DCollection
plt.rcParams.update({
    'text.usetex': True, 'font.family': 'serif',
    'text.latex.preamble': r'\usepackage{mathptmx}\usepackage{amsmath}\usepackage{bm}',
    'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'lines.linewidth': 1.0, 'savefig.dpi': 600, 'pdf.fonttype': 42})

def crop_pdf(path, margin_pt=2.0, dpi=144):
    """Crop a one-page PDF to its visible content (raster bounding box, then MediaBox via pypdf)."""
    import subprocess, tempfile, os
    from PIL import Image
    from pypdf import PdfReader, PdfWriter
    with tempfile.TemporaryDirectory() as td:
        subprocess.run(['pdftoppm', '-png', '-r', str(dpi), '-singlefile', path, os.path.join(td, 'p')], check=True)
        im = np.asarray(Image.open(os.path.join(td, 'p.png')).convert('L'))
    ys, xs = np.where(im < 250); h, w = im.shape
    r = PdfReader(path); pg = r.pages[0]; W, H = float(pg.mediabox.width), float(pg.mediabox.height); x0m, y0m = float(pg.mediabox.left), float(pg.mediabox.bottom)
    k = 72.0/dpi
    L, R = x0m + xs.min()*k - margin_pt, x0m + (xs.max() + 1)*k + margin_pt
    T, B = y0m + H - ys.min()*k + margin_pt, y0m + H - (ys.max() + 1)*k - margin_pt
    pg.mediabox.lower_left = (max(L, x0m), max(B, y0m)); pg.mediabox.upper_right = (min(R, x0m + W), min(T, y0m + H)); pg.cropbox = pg.mediabox
    wr = PdfWriter(); wr.add_page(pg); wr.write(path)

TW = 7.0                                    # text width of the journal template [in]
BLUE, VERM, ORNG, GREY, GREEN, PURP = '#0072B2', '#D55E00', '#E69F00', '#6E6E6E', '#009E73', '#CC79A7'
BHAT = '#00543A'          # dark green for the rear axle, readable on the terrain colour
import matplotlib.patheffects as pe
HALO = []                 # no halos: labels use dark versions of the line colours on a light surface
DARK = {VERM: '#9A3A00', BHAT: '#00432E', PURP: '#7A2F68', BLUE: '#00466F', GREEN: '#006B4C', 'k': 'k', GREY: '#444444'}
dk = lambda c: DARK.get(c, c)
FSC = 1.0                 # font scale, set per figure in __main__
SURF = '#ece5d6'          # light terrain colour, for dark labels

def arrow2(ax, a, b, color='k', lw=0.9, ms=7, **kw):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=ms, color=color, lw=lw, shrinkA=0, shrinkB=0, **kw))

# =============================================================== simulation results
from spatial import LPATH
from spatial_metrics import lapstats
def fig_rms():
    runs = [('n_c', 'feedback only', GREY, 'o', '-'),
            ('t_c', r'time memory, constant $v$', ORNG, 'v', '-'), ('t_v', r'time memory, varying $v$', VERM, 'v', (0, (3, 1.5))),
            ('sp_c', r'spatial memory, constant $v$', '#56B4E9', 's', '-'), ('sp_v', r'spatial memory, varying $v$', BLUE, 's', (0, (3, 1.5)))]
    fig, axs = plt.subplots(1, 2, figsize=(TW, 2.25))
    for nm, lab, c, mk, ls in runs:
        A = lapstats(f'{RES}/S_{nm}.npz'); k = np.arange(1, len(A) + 1)
        kw = dict(color=c, marker=mk, ms=2.6, lw=0.9, ls=ls, mfc='white', mew=0.7, label=lab)
        axs[0].semilogy(k, A[:, 0], **kw); axs[1].semilogy(k, A[:, 1], **kw)
    axs[0].set_ylabel(r'RMS of $d$ over the lap [m]'); axs[1].set_ylabel(r'RMS of $\delta - a^\star$ over the lap [m$^{-1}$]')
    for a, t in zip(axs, ('(a)', '(b)')):
        a.set_xlabel('lap'); a.set_xlim(0.5, 30.5); a.set_xticks([1, 5, 10, 15, 20, 25, 30]); a.grid(which='major', alpha=0.25, lw=0.4)
        a.text(0.015, 1.03, t, transform=a.transAxes)
    axs[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axs[1].set_yticks([1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2]); axs[1].set_yticklabels([r'$10^{-3}$', r'$2\cdot10^{-3}$', r'$5\cdot10^{-3}$', r'$10^{-2}$', r'$2\cdot10^{-2}$', r'$5\cdot10^{-2}$'])
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.07), handlelength=2.6, columnspacing=1.2)
    fig.tight_layout(w_pad=2.0); fig.savefig('fig_sp_rms.pdf', bbox_inches='tight', pad_inches=0.02); plt.close(fig)

def fig_delta():
    fig, axs = plt.subplots(1, 3, figsize=(TW, 2.2), gridspec_kw=dict(width_ratios=[1.15, 1.15, 0.9]))
    D = np.load(f'{RES}/S_sp_v.npz'); st = D['stot']; last = 29
    m = (st >= last*LPATH) & (st < (last + 1)*LPATH); o = np.argsort(D['s'][m])
    T = np.load(f'{RES}/S_t_v.npz'); mt = (T['stot'] >= last*LPATH) & (T['stot'] < (last + 1)*LPATH); ot = np.argsort(T['s'][mt])
    axs[0].plot(T['s'][mt][ot], T['delta'][mt][ot], color=VERM, lw=0.6, alpha=0.8, label=r'$\delta$, time memory')
    axs[0].plot(D['s'][m][o], D['delta'][m][o], color=BLUE, lw=0.9, label=r'$\delta$, spatial memory')
    axs[0].plot(D['s'][m][o], D['astar'][m][o], color='k', lw=1.0, ls=(0, (4, 2)), label=r'$a^\star(s)$')
    axs[0].set_xlabel(r'$s$ [m]'); axs[0].set_ylabel(r'[m$^{-1}$]'); axs[0].set_xlim(0, LPATH); axs[0].set_ylim(-0.042, 0.045)
    axs[0].legend(loc='upper right', frameon=False, handlelength=2.2)
    C = np.load(f'{RES}/S_sp_c.npz')
    for X, c, ls, lab in ((C, '#56B4E9', '-', r'constant $v$'), (D, BLUE, (0, (3, 1.5)), r'varying $v$')):
        mm = X['stot'] < 3*LPATH
        axs[1].semilogy(X['stot'][mm], np.abs(X['d'][mm]), color=c, ls=ls, lw=0.8, label=lab)
        axs[2].plot(X['t'][mm], X['v'][mm], color=c, ls=ls, lw=0.9)
    for k in (1, 2): axs[1].axvline(k*LPATH, color=GREY, lw=0.4, ls=':')
    axs[1].set_xlabel(r'$s$ [m]'); axs[1].set_ylabel(r'$|d|$ [m]'); axs[1].set_ylim(1e-6, 1); axs[1].set_xlim(0, 3*LPATH); axs[1].legend(loc='upper right', frameon=False)
    axs[2].set_xlabel(r'$t$ [s]'); axs[2].set_ylabel(r'$v$ [m/s]'); axs[2].set_ylim(0.9, 2.1)
    for a, t in zip(axs, ('(a)', '(b)', '(c)')): a.grid(alpha=0.25, lw=0.4); a.text(0.015, 1.03, t, transform=a.transAxes)
    fig.tight_layout(w_pad=1.6); fig.savefig('fig_sp_delta.pdf', bbox_inches='tight', pad_inches=0.02); plt.close(fig)

def fig_terrains():
    """Top row: non-sinusoidal terrains with the path; bottom row: RMS of d per lap (varying speed)."""
    from matplotlib.colors import LinearSegmentedColormap
    from spatial import gam
    cmap = LinearSegmentedColormap.from_list('hyps', ['#9fc49a', '#cfe0a9', '#ecdcab', '#d4b48a', '#b39c86', '#f4f3ef'])
    T = [('rand7', r'random terrain'), ('geo0', r'Maunga Whau (Auckland)'), ('geo2', r'Cumberland Mountains (Tennessee)')]
    fig, axs = plt.subplots(2, 3, figsize=(TW, 4.1), gridspec_kw=dict(height_ratios=[1.0, 1.0]))
    ph = np.linspace(0, 2*np.pi, 400); P = np.array([gam(p) for p in ph])
    ls = LightSource(azdeg=315, altdeg=45)
    for j, (nm, title) in enumerate(T):
        G = np.load(f'{RES}/grid_{nm}.npz'); Hg = G['H']; ext = [G['xs'][0], G['xs'][-1], G['ys'][0], G['ys'][-1]]
        rgb = ls.shade(Hg, cmap=cmap, vert_exag=6, blend_mode='soft', dx=G['xs'][1] - G['xs'][0], dy=G['ys'][1] - G['ys'][0])
        a = axs[0, j]; a.imshow(rgb, extent=ext, origin='lower', interpolation='bilinear')
        lv = np.arange(np.floor(Hg.min()/0.1)*0.1, Hg.max(), 0.1)
        a.contour(G['xs'], G['ys'], Hg, levels=lv, colors='k', linewidths=0.25, alpha=0.45)
        a.plot(P[:, 0], P[:, 1], color='white', lw=2.2); a.plot(P[:, 0], P[:, 1], color='k', lw=0.9, ls=(0, (4, 2)))
        a.set_xlim(-8.5, 8.5); a.set_ylim(-6.5, 6.5); a.set_aspect('equal')
        a.set_xticks([-8, -4, 0, 4, 8]); a.set_yticks([-6, -3, 0, 3, 6]); a.tick_params(labelsize=6.5)
        a.set_xlabel(r'$x$ [m]', labelpad=1); 
        if j == 0: a.set_ylabel(r'$y$ [m]', labelpad=1)
        a.set_title(r'(%s) %s' % ('abc'[j], title), fontsize=8, pad=3)
        b = axs[1, j]
        for mode, lab, c, mk, lsty in (('none', 'feedback only', GREY, 'o', '-'), ('time', 'time memory', VERM, 'v', (0, (3, 1.5))), ('spatial', 'spatial memory', BLUE, 's', '-')):
            A = lapstats(f'{RES}/R_{nm}_{mode}.npz'); k = np.arange(1, len(A) + 1)
            b.semilogy(k, A[:, 0], color=c, marker=mk, ms=2.3, lw=0.9, ls=lsty, mfc='white', mew=0.6, label=lab)
        b.set_xlabel('lap'); b.set_xlim(0.5, 30.5); b.set_xticks([1, 10, 20, 30]); b.set_ylim(1e-5, 1.5e-1); b.grid(alpha=0.25, lw=0.4)
        b.set_title(r'(%s)' % 'def'[j], fontsize=8, pad=3)
        if j == 0: b.set_ylabel(r'RMS of $d$ over the lap [m]'); b.legend(loc='upper right', frameon=False, fontsize=6.5)
    fig.tight_layout(h_pad=1.2, w_pad=1.0); fig.savefig('fig_terrains.pdf'); plt.close(fig); crop_pdf('fig_terrains.pdf')

def fig_traj():
    """Sinusoidal terrain: (a) top view with the path and the first lap from d(0) = 0.25 m;
    (b) lateral offset d along the lap: feedback only (lap 30) and spatial memory (laps 2 and 30), varying speed."""
    from matplotlib.colors import LinearSegmentedColormap
    from spatial import gam
    cmap = LinearSegmentedColormap.from_list('hyps', ['#9fc49a', '#cfe0a9', '#ecdcab', '#d4b48a', '#b39c86', '#f4f3ef'])
    fig, axs = plt.subplots(1, 2, figsize=(3.45, 1.75), gridspec_kw=dict(width_ratios=[1.0, 1.05]))
    xs = np.linspace(-8.5, 8.5, 300); ys = np.linspace(-6.5, 6.5, 240); X, Y = np.meshgrid(xs, ys)
    Hg = 0.3*np.sin(0.6*X)*np.cos(0.5*Y)
    rgb = LightSource(azdeg=315, altdeg=45).shade(Hg, cmap=cmap, vert_exag=6, blend_mode='soft', dx=xs[1] - xs[0], dy=ys[1] - ys[0])
    a = axs[0]; a.imshow(rgb, extent=[xs[0], xs[-1], ys[0], ys[-1]], origin='lower', interpolation='bilinear')
    a.contour(xs, ys, Hg, levels=np.arange(-0.3, 0.31, 0.1), colors='k', linewidths=0.25, alpha=0.45)
    ph = np.linspace(0, 2*np.pi, 400); P = np.array([gam(p) for p in ph])
    a.plot(P[:, 0], P[:, 1], color='k', lw=0.8, ls=(0, (4, 2)), label=r'path $\gamma$')
    D = np.load(f'{RES}/S_sp_v.npz'); m = D['stot'] < LPATH
    a.plot(D['x'][m], D['y'][m], color=BLUE, lw=0.9, label='lap 1')
    a.plot(D['x'][0], D['y'][0], 'o', color=BLUE, ms=2.5)
    a.set_xlim(-8.5, 8.5); a.set_ylim(-6.5, 6.5); a.set_aspect('equal'); a.set_xticks([-8, 0, 8]); a.set_yticks([-6, 0, 6])
    a.tick_params(labelsize=6); a.set_xlabel(r'$x$ [m]', labelpad=0); a.set_ylabel(r'$y$ [m]', labelpad=0)
    a.text(0.0, 1.03, '(a)', transform=a.transAxes, fontsize=7)
    b = axs[1]; N = np.load(f'{RES}/S_n_v.npz')
    for Z, lap, c, ls, lab in ((N, 29, GREY, '-', 'feedback only, lap 30'), (D, 1, ORNG, (0, (3, 1.5)), 'spatial memory, lap 2'), (D, 29, BLUE, '-', 'spatial memory, lap 30')):
        mm = (Z['stot'] >= lap*LPATH) & (Z['stot'] < (lap + 1)*LPATH); o = np.argsort(Z['s'][mm])
        b.plot(Z['s'][mm][o], 1e3*Z['d'][mm][o], color=c, ls=ls, lw=0.8, label=lab)
    b.set_xlim(0, LPATH); b.set_xlabel(r'$s$ [m]', labelpad=0); b.set_ylabel(r'$d$ [mm]', labelpad=0); b.tick_params(labelsize=6)
    b.set_ylim(-8, 8); b.grid(alpha=0.25, lw=0.4)
    h, l = b.get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', ncol=3, frameon=False, fontsize=5.5, handlelength=1.8, columnspacing=0.8, bbox_to_anchor=(0.55, 1.08))
    b.text(0.0, 1.03, '(b)', transform=b.transAxes, fontsize=7)
    fig.tight_layout(w_pad=0.8, pad=0.2); fig.savefig('fig_traj.pdf', bbox_inches='tight', pad_inches=0.02); plt.close(fig)

if __name__ == '__main__':
    import sys
    which = sys.argv[1:] or ['delta', 'terrains', 'traj', 'rms']
    SC = {}
    for w in which:
        FSC = SC.get(w, 1.0)
        with plt.rc_context({'font.size': 8*FSC}):
            globals()['fig_' + w]()
        print('ok', w)
