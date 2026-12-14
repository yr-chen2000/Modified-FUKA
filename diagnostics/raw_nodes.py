"""An endpoint inequality for any monotone, thermodynamically consistent cold barotrope."""
import sys
from pathlib import Path
import numpy as np

for path in map(Path,sys.argv[1:]):
    idx,n,energy,pressure=np.loadtxt(str(path),skiprows=9,usecols=(0,1,2,3),dtype=np.longdouble).T
    # energy is tabulated as e/c^2. The same unit conversions as the Lorene reader
    # are used for H ranges; the baryon mass scale cancels in the inequality.
    p=pressure*np.longdouble('1.80123683248503e-39')
    e=energy*np.longdouble('1.61887093132742e-18')
    rho=n*np.longdouble('1.61887093132742e-18')*np.longdouble('1.660539040e-24')*np.longdouble('1e39')
    h=(e+p)/rho
    dr,dp,dh=np.diff(rho),np.diff(p),np.diff(h)
    valid=(dr>0)&(dp>0)
    lower,upper=dp/rho[1:],dp/rho[:-1]
    miss=np.maximum(np.maximum(lower-dh,dh-upper),0)/((lower+upper)/2)
    Hmid=(np.log(h[1:])+np.log(h[:-1]))/2
    print(path.name,'records',len(h),'nonmonotone intervals',(len(valid)-valid.sum()))
    for lo,hi in [(.001,.02),(.02,.22),(.001,.22)]:
        sel=valid&(Hmid>=lo)&(Hmid<hi)
        worst=np.flatnonzero(sel)[np.argmax(miss[sel])]
        print('Hmid',lo,hi,'intervals',sel.sum(),'outside_bounds',((miss>1.e-8)&sel).sum(),
              'worst_input_rows',int(idx[worst]),int(idx[worst+1]),'nB',float(n[worst]),float(n[worst+1]),
              'delta_h',float(dh[worst]),'allowed',float(lower[worst]),float(upper[worst]),
              'fractional_distance_to_nearest_bound',float(miss[worst]))
