"""Constants of Theorem 5.3 (backstepping form), sampled over the region Omega_r = {V(xi) <= r^2}.

Feedback alpha = -k2*y + delta, y = d' + k1*d, delta(s) = sat_M(delta(s-L)) - mu*y.
z = (k1*d, d' + k1*d), V = ||z||^2; nominal rate q0 = 2*min(k1, b_lo*k2 - k1);
residual w = (b - b0)*delta + phi(s,xi) - phi(s,0), |w| <= (l_phi + L_b*dbar)*||xi||, dbar = M + mu*r;
||xi|| <= kappa*||z||, kappa = ||[[1/k1, 0], [-1, 1]]||; margin q_K = q0 - 3*kappa*(l_phi + L_b*dbar) (eq. 21).
Initial condition (eq. 22): V(xi0) + (1/mu) int b0 (sat delta0 - a*)^2 < r^2; a priori (eq. 23) with b_up and a_bar_max.
"""
import numpy as np, os
from model import hess
from spatial import *
k1,k2=float(os.environ.get('RLC_K1','0.375')),float(os.environ.get('RLC_K2','1.5'))
cmin=k1/k2; kappa=np.linalg.norm(np.array([[1/k1,0],[-1,1]]),2)
def bc_at(s,xi):
    ph=phi_of_s(s); X=gam(ph); g1=gam1(ph); T=g1/np.linalg.norm(g1); N=np.array([-T[1],T[0]])
    d,dp=xi; k=curv(ph); kp=dcurv_ds(ph); psi=np.arctan2(dp,1-k*d)
    th=np.arctan2(T[1],T[0])+psi; b,c=terrain_bc(*(X+d*N),th); f0,g0=f0g0(d,dp,psi,k,kp)
    return b,c,f0,g0
def phi(s,xi):
    b,c,f0,g0=bc_at(s,xi); return (1-b)*f0+g0*c
rng=np.random.default_rng(0)
sb=0;H2=0
for _ in range(int(os.environ.get('RLC_NS','20000'))):
    s=rng.uniform(0,LPATH); ph=phi_of_s(s); X=gam(ph); g1=gam1(ph); T=g1/np.linalg.norm(g1); N=np.array([-T[1],T[0]])
    P=X+rng.uniform(-1.5,1.5)*N; sb=max(sb,np.linalg.norm(grad(*P))); H2=max(H2,np.linalg.norm(hess(*P),2))
blo,bup=1/np.sqrt(1+sb**2),1+sb**2
q0=2*min(k1,blo*k2-k1)
ss=np.linspace(0,LPATH,4001); b0=np.array([bc_at(s,(0,0))[0] for s in ss])
a2=np.trapezoid(b0*np.array([astar_of_s(x)**2 for x in ss]),ss)
abm=float(os.environ.get('RLC_ABARMAX','0.0458'))
d0,psi0=0.25,0.02; dp0=(1-curv(0.0)*d0)*np.tan(psi0); V0=(k1*d0)**2+(dp0+k1*d0)**2
print(f"k1={k1} k2={k2} c_min={cmin:.4f} kappa={kappa:.4f} | slope bound {sb:.4f}, H2={H2:.4f}, b in [{blo:.4f},{bup:.4f}], q0={q0:.4f}, int b0 a*^2={a2:.5f}, sqrt(V(xi0))={np.sqrt(V0):.4f}, ||xi0||={np.hypot(d0,dp0):.4f}")
for r in [float(x) for x in os.environ.get('RLC_RS','0.4').split(',')]:
    lp=0;Lb=0
    for _ in range(int(os.environ.get('RLC_NW','6000'))):
        s=rng.uniform(0,LPATH); u=rng.normal(size=2); u/=np.linalg.norm(u); z=u*r*np.sqrt(rng.uniform(0,1))
        xi=np.array([z[0]/k1, z[1]-z[0]]); nx=np.linalg.norm(xi)
        if nx<1e-6: continue
        lp=max(lp,abs(phi(s,xi)-phi(s,(0,0)))/nx); Lb=max(Lb,abs(bc_at(s,xi)[0]-bc_at(s,(0,0))[0])/nx)
    for mu in [float(g) for g in os.environ.get('RLC_GAMS','0.5,1,2.5').split(',')]:
        M=float(os.environ.get('RLC_M','0.05')); dbar=M+mu*r; qK=q0-3*kappa*(lp+Lb*dbar)
        W0=V0+a2/mu; Wapr=V0+bup*LPATH*abm**2/mu
        print(f"r={r} (|d|<={r/k1:.2f}): l_phi={lp:.4f} L_b={Lb:.4f} | mu={mu}: dbar={dbar:.3f} q_K={qK:.3f}  sqrt(W0)={np.sqrt(W0):.4f} (eq:roa needs < r)  a priori sqrt={np.sqrt(Wapr):.4f}")
