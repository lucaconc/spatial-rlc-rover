"""Per-lap statistics computed with respect to the arc length."""
import numpy as np
from spatial import LPATH
def lapstats(f):
    D=np.load(f); st=D['stot']; n=int(np.floor(st[-1]/LPATH))+1
    out=[]
    for k in range(n):
        m=(st>=k*LPATH)&(st<(k+1)*LPATH)
        if m.sum()<10: continue
        s=st[m]; ds=np.gradient(s); Lk=s[-1]-s[0]
        out.append((np.sqrt(np.sum(D['d'][m]**2*ds)/Lk), np.sqrt(np.sum((D['delta'][m]-D['astar'][m])**2*ds)/Lk), np.abs(D['d'][m]).max(), D['t'][m][-1]-D['t'][m][0]))
    return np.array(out)
