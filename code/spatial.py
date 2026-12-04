"""Spatial repetitive learning for path following on unknown terrain.

Reference: closed planar path gamma (ellipse R1 x R2), arc length s in [0, Lpath).
Tubular coordinates: s (closest-point projection), lateral offset d, heading error psi.
Lateral dynamics in the arc-length domain (prime = d/ds):
    d'  = (1 - k d) tan(psi)
    d'' = f0(s, d, d') + g0(s, d, d') * k_h,
    f0 = -(k' d + k d') tan(psi) - k (1 - k d) sec^2(psi),   g0 = (1 - k d)^2 sec^3(psi),
where k_h = b * kappa_g + c is the horizontal curvature of the rover path,
    b = (1 + p^2)^{3/2} / sqrt(S),   c = -q tau' Hess(H) tau / S,   kappa_g = tan(sigma)/l.
Nominal (flat) inversion: kappa_g = (alpha - f0) / g0  gives  d'' = alpha + htilde,
    htilde = (b - 1)(alpha - f0) + g0 c.
"""
import numpy as np
from model import H, grad, hess, L as WHEELBASE, R1, R2

# ---------------- path geometry (ellipse, parameter phi)
def gam(ph):   return np.array([R1*np.cos(ph), R2*np.sin(ph)])
def gam1(ph):  return np.array([-R1*np.sin(ph), R2*np.cos(ph)])
def gam2(ph):  return np.array([-R1*np.cos(ph), -R2*np.sin(ph)])
def speed(ph): return np.hypot(R1*np.sin(ph), R2*np.cos(ph))          # |gamma'(phi)|
def curv(ph):  return R1*R2/speed(ph)**3                               # signed curvature (counterclockwise)
def dcurv_ds(ph):
    sp = speed(ph); dsp = ((R1**2 - R2**2)*np.sin(ph)*np.cos(ph))/sp   # d|gamma'|/dphi
    return -3*R1*R2*dsp/sp**4/sp                                       # dk/ds = (dk/dphi)/|gamma'|
_PH = np.linspace(0, 2*np.pi, 200001)
_SP = speed(_PH)
_S = np.concatenate([[0], np.cumsum(0.5*(_SP[1:] + _SP[:-1])*np.diff(_PH))])
LPATH = _S[-1]
def s_of_phi(ph): return np.interp(np.mod(ph, 2*np.pi), _PH, _S)
def phi_of_s(s):  return np.interp(np.mod(s, LPATH), _S, _PH)
def path_angle(ph):
    g1 = gam1(ph); return np.arctan2(g1[1], g1[0])

def project(X, ph0):
    """Closest point on the ellipse to X (Newton from ph0). Returns phi."""
    ph = ph0
    for _ in range(20):
        r = gam(ph) - X; g1 = gam1(ph); g2 = gam2(ph)
        fval = r @ g1; fd = g1 @ g1 + r @ g2
        step = fval/fd; ph -= step
        if abs(step) < 1e-13: break
    return ph

def wrap(a): return (a + np.pi) % (2*np.pi) - np.pi

def path_coords(x, y, th, ph0):
    """(phi, s, d, psi, k, k', d') of the rover with horizontal position (x,y) and heading th."""
    X = np.array([x, y]); ph = project(X, ph0)
    g1 = gam1(ph); T = g1/np.linalg.norm(g1); N = np.array([-T[1], T[0]])
    d = (X - gam(ph)) @ N; psi = wrap(th - np.arctan2(T[1], T[0]))
    k = curv(ph); kp = dcurv_ds(ph); dp = (1 - k*d)*np.tan(psi)
    return ph, s_of_phi(ph), d, psi, k, kp, dp

def f0g0(d, dp, psi, k, kp):
    sec = 1/np.cos(psi)
    f0 = -(kp*d + k*dp)*np.tan(psi) - k*(1 - k*d)*sec**2
    g0 = (1 - k*d)**2*sec**3
    return f0, g0

def terrain_bc(x, y, th):
    """Scalar gain b and drift c of the horizontal curvature k_h = b kappa_g + c."""
    g = grad(x, y); Hs = hess(x, y)
    tau = np.array([np.cos(th), np.sin(th)]); nu = np.array([-np.sin(th), np.cos(th)])
    p, q = g @ tau, g @ nu; S = 1 + p*p + q*q
    return (1 + p*p)**1.5/np.sqrt(S), -q*(tau @ Hs @ tau)/S

def astar_of_s(s):
    """Exact spatial feedforward a*(s) = -((b0 - 1) k + c0)/b0 on the path."""
    ph = phi_of_s(s); X = gam(ph); th = path_angle(ph)
    b0, c0 = terrain_bc(X[0], X[1], th); k = curv(ph)
    return -((b0 - 1)*k + c0)/b0
