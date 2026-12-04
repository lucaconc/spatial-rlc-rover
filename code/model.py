"""Rover model on unknown terrain z = H(x,y): kinematic car without slip,
speed v along the surface, tracked acceleration w (Section 2 and Section 5)."""
import numpy as np

# ---------------- vehicle, reference, controller
L = 0.5; T = 20.0; R1 = 6.0; R2 = 4.0; w0 = 2*np.pi/T
import os
dt = float(os.environ.get("RLC_DT", "0.005")); N = int(round(T/dt))
k1, k2 = 1.0, 1.8
I2 = np.eye(2); Z2 = np.zeros((2, 2))
A = np.block([[Z2, I2], [Z2, Z2]]); B = np.vstack([Z2, I2]); F = np.hstack([-k1*I2, -k2*I2])

# ---------------- terrain (unknown to the controller)
Ah, kx, ky = float(os.environ.get('RLC_AH', '0.3')), 0.6, 0.5      # amplitude [m], wavenumbers [rad/m]: wavelengths 10.5 m and 12.6 m
def H(x, y):    return Ah*np.sin(kx*x)*np.cos(ky*y)
def grad(x, y): return np.array([Ah*kx*np.cos(kx*x)*np.cos(ky*y), -Ah*ky*np.sin(kx*x)*np.sin(ky*y)])
def hess(x, y):
    return np.array([[-Ah*kx**2*np.sin(kx*x)*np.cos(ky*y), -Ah*kx*ky*np.cos(kx*x)*np.sin(ky*y)],
                     [-Ah*kx*ky*np.cos(kx*x)*np.sin(ky*y), -Ah*ky**2*np.sin(kx*x)*np.cos(ky*y)]])

# ---------------- optional non-sinusoidal terrains (environment variable RLC_TERRAIN):
#   'rand<seed>'  random field with Gaussian spectrum (RMS slope RLC_RSLOPE, feature size RLC_RCORR)
#   'geo<i>'      real place i of geo.json (cosine-series fit of a public DEM, scaled to the track window)
# Both are cosine series on the window [-9,9] x [-7,7] m with NX x NY modes (RLC_TDET = NX, NY = round(NX*28/36)).
TERRAIN = os.environ.get("RLC_TERRAIN", "sine")
if TERRAIN != "sine":
    import json
    WXT, WYT = 18.0, 14.0
    NXT = int(os.environ.get("RLC_TDET", "24")); NYT = int(round(NXT*28/36))
    KX = np.arange(NXT)*np.pi/WXT; KY = np.arange(NYT)*np.pi/WYT
    TAPER = np.exp(-1.5*((np.arange(NXT)/NXT)[:, None]**2 + (np.arange(NYT)/NYT)[None, :]**2))
    if TERRAIN.startswith("geo"):
        G = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "geo.json")))[int(TERRAIN[3:])]
        NXT = min(NXT, G["cap"]); NYT = int(round(NXT*28/36)); KX = KX[:NXT]; KY = KY[:NYT]; TAPER = TAPER[:NXT, :NYT]
        TA = np.array(G["a"])[:NXT, :NYT]*float(os.environ.get("RLC_RELIEF", "1"))*TAPER
    else:
        rng = np.random.default_rng(int(TERRAIN[4:])); rc = float(os.environ.get("RLC_RCORR", "3"))
        TA = rng.standard_normal((NXT, NYT))*np.exp(-(KX[:, None]**2 + KY[None, :]**2)*rc*rc/8); TA[0, 0] = 0
        s2 = np.sum(TA**2*(KX[:, None]**2 + KY[None, :]**2)/(np.where(KX > 0, 2, 1)[:, None]*np.where(KY > 0, 2, 1)[None, :]))
        TA *= float(os.environ.get("RLC_RSLOPE", "0.15"))/np.sqrt(s2)
    def _trig(x, y):
        X, Y = x + WXT/2, y + WYT/2
        return np.cos(KX*X), np.sin(KX*X), np.cos(KY*Y), np.sin(KY*Y)
    def H(x, y):
        cx, sx, cy, sy = _trig(x, y); return cx @ TA @ cy
    def grad(x, y):
        cx, sx, cy, sy = _trig(x, y); return np.array([-(KX*sx) @ TA @ cy, -cx @ TA @ (KY*sy)])
    def hess(x, y):
        cx, sx, cy, sy = _trig(x, y)
        hxy = (KX*sx) @ TA @ (KY*sy)
        return np.array([[-(KX**2*cx) @ TA @ cy, hxy], [hxy, -cx @ TA @ (KY**2*cy)]])

def ref(t):
    c, s = np.cos(w0*t), np.sin(w0*t)
    return (np.array([R1*c, R2*s]), np.array([-R1*w0*s, R2*w0*c]), np.array([-R1*w0**2*c, -R2*w0**2*s]))

def dist(z, u):
    """Terrain-induced disturbance d(z,u) = [d_x, d_y, d_theta, 0] of Section 2."""
    x, y, th, v = z; w, sg = u
    g = grad(x, y); Hs = hess(x, y)
    tau = np.array([np.cos(th), np.sin(th)]); nu = np.array([-np.sin(th), np.cos(th)])
    p, q = g @ tau, g @ nu; G = 1 + g @ g
    dxy = v*(1/np.sqrt(1 + p*p) - 1)*tau
    dth = v/L*np.tan(sg)*((1 + p*p)/np.sqrt(G) - 1) - v*q*(tau @ Hs @ tau)/(G*np.sqrt(1 + p*p))
    return np.array([dxy[0], dxy[1], dth, 0.0])

def f(z, u):
    x, y, th, v = z; w, sg = u
    return np.array([v*np.cos(th), v*np.sin(th), v/L*np.tan(sg), w]) + dist(z, u)
