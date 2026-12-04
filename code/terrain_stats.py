"""Slope bound g_bar on the terrain window and max |a*| along the path (Sections 6.1 and 6.3).

    RLC_TERRAIN=geo0 python3 terrain_stats.py      (sine, rand7, geo0, geo2)
"""
import os, numpy as np
from model import grad
from spatial import LPATH, astar_of_s
xs = np.linspace(-9, 9, 181); ys = np.linspace(-7, 7, 141)
g = max(np.linalg.norm(grad(x, y)) for x in xs for y in ys)
a = np.array([astar_of_s(s) for s in np.linspace(0, LPATH, 4000, endpoint=False)])
print(f"{os.environ.get('RLC_TERRAIN', 'sine')}: g_bar = {g:.3f} (slope {np.degrees(np.arctan(g)):.1f} deg), "
      f"a* in [{a.min():.4f}, {a.max():.4f}] 1/m, max |a*| = {np.abs(a).max():.4f}, RMS {np.sqrt((a**2).mean()):.4f}")
if os.environ.get('RLC_TERRAIN', 'sine') == 'sine':
    import model
    H2 = model.Ah*(model.kx**2 + model.ky**2); kmax = 6.0/4.0**2   # ellipse 6 x 4: max curvature R1/R2^2
    print(f"sine: analytic H2 = A_h (k_x^2 + k_y^2) = {H2:.4f} 1/m, k_max = {kmax:.4f} 1/m, "
          f"Proposition 5.4(a): a_bar <= {np.sqrt(1 + g*g)*(g*g*kmax + g*H2):.4f} 1/m (with g_bar = A_h max(k_x, k_y) = {model.Ah*max(model.kx, model.ky):.3f})")
