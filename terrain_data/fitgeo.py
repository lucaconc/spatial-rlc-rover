import numpy as np, json, matplotlib, os, sys
from scipy.fft import dctn
from scipy.interpolate import RegularGridInterpolator as RGI
sd=os.path.join(os.path.dirname(matplotlib.__file__),'mpl-data','sample_data')
NX,NY=36,28; WX,WY=18.0,14.0
def fit(Z, dx, dy, cx, cy, wreal, name, place, src, cap=36):
    hreal=wreal*WY/WX; f=WX/wreal
    ys=np.arange(Z.shape[0])*dy; xs=np.arange(Z.shape[1])*dx
    I=RGI((ys,xs),Z,bounds_error=True)
    P,Q=288,224
    gx=cx-wreal/2+wreal*(np.arange(P)+0.5)/P; gy=cy-hreal/2+hreal*(np.arange(Q)+0.5)/Q
    YY,XX=np.meshgrid(gy,gx,indexing='ij'); H=I(np.c_[YY.ravel(),XX.ravel()]).reshape(Q,P)*f
    H-=H.mean(); X=dctn(H,type=2); a=X/(P*Q); a[0,:]/=2; a[:,0]/=2
    a=a[:NY,:NX].T.copy()
    a=a.copy(); at=a*np.exp(-((np.arange(NX)/NX)[:,None]**2+(np.arange(NY)/NY)[None,:]**2)*1.5)
    x=np.linspace(-WX/2,WX/2,181); y=np.linspace(-WY/2,WY/2,141); kxs=np.arange(NX)*np.pi/WX; kys=np.arange(NY)*np.pi/WY
    cxm=np.cos(np.outer(x+WX/2,kxs)); sxm=np.sin(np.outer(x+WX/2,kxs)); cym=np.cos(np.outer(y+WY/2,kys)); sym=np.sin(np.outer(y+WY/2,kys))
    Hx=-(sxm*kxs)@at@cym.T; Hy=-cxm@at@(sym*kys).T; Hv=cxm@at@cym.T; sl=np.hypot(Hx,Hy)
    print(f"{name}: 1 m = {1/f:.1f} m, relief {Hv.min():.2f}..{Hv.max():.2f}, slope max {sl.max():.2f} rms {np.sqrt((sl**2).mean()):.2f}; real {(Z.min(),Z.max())}")
    return dict(name=name, place=place, src=src, mpm=round(1/f,2), cap=cap, a=[[float(f'{v:.4g}') for v in row] for row in a])
out=[]
v=np.loadtxt('volcano.csv',delimiter=',',skiprows=1); Zv=v.T
out.append(fit(Zv,10,10,430,300,750,'Maunga Whau (Mt Eden)','Auckland, New Zealand','R dataset "volcano", 10 m grid'))
G=np.load('sh_grid.npy'); G=np.where(np.isnan(G),np.nanmean(G),G)
j,k=np.unravel_index(np.argmax(G),G.shape)
out.append(fit(G,30,30,k*30+150,j*30+700,4400,'Mount St. Helens crater','Washington, USA','USGS DEM, 30 m grid, after the 1980 eruption'))
z=np.load(sd+'/jacksboro_fault_dem.npz'); E=z['elevation'].astype(float)[::-1]
dxj=float(z['dx'])*111320*np.cos(np.radians(36.6)); dyj=float(z['dy'])*110574
out.append(fit(E,dxj,dyj,E.shape[1]*dxj*0.5,E.shape[0]*dyj*0.5,9000,'Cumberland Mountains','Jacksboro fault, Tennessee, USA','USGS 3 arc-second DEM'))
t=np.load(sd+'/topobathy.npz'); T=t['topo'].astype(float); lo=t['longitude']; la=t['latitude']
dxt=float(lo[1]-lo[0])*111320*np.cos(np.radians(49)); dyt=float(la[1]-la[0])*110574
ci=106; cj=81
out.append(fit(T,dxt,dyt,ci*dxt,cj*dyt,40000,'Coast Mountains near Garibaldi','British Columbia, Canada','regional topography grid, about 2.5 km',cap=14))
json.dump(out,open('geo.json','w'),separators=(',',':')); print(os.path.getsize('geo.json'))
