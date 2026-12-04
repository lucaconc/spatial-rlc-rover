"""Height maps of the non-sinusoidal terrains on a 0.05 m grid (for Figure 5): writes <results>/grid_<name>.npz.

    RLC_TERRAIN=rand7 python3 make_terrain_grids.py   (likewise geo0, geo2)
"""
import os, numpy as np
import model
res = os.environ.get('RLC_RESULTS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results'))
name = os.environ.get('RLC_TERRAIN', 'sine')
xs = np.linspace(-9, 9, 361); ys = np.linspace(-7, 7, 281)
H = np.array([[model.H(x, y) for x in xs] for y in ys])
G = np.array([[model.grad(x, y) for x in xs] for y in ys])
np.savez(os.path.join(res, f'grid_{name}.npz'), xs=xs, ys=ys, H=H, Gx=G[..., 0], Gy=G[..., 1], NX=model.NXT if name != 'sine' else 0)
print(f'{name}: relief {H.min():.3f}..{H.max():.3f} m, max slope on the window {np.hypot(G[...,0], G[...,1]).max():.3f}')
