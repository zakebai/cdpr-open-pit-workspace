import json, numpy as np
from pit2 import *
out={}
h=2.5; xs=np.arange(-cx+h/2,cx,h); ys=np.arange(-cy+h/2,cy,h)
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C)
    for eps in (0.03,0.05):
        for hc in (5.,10.):
            n=rig=rob=clr=0
            for x in xs:
                for y in ys:
                    z=zs(x,y)
                    if not (0<z<D): continue
                    n+=1; p=np.array([x,y,z+hc])
                    _,_,_,W,_=ik(A,B,p)
                    if not feasible_many(W,[np.array([0,0,m0*g0,0,0,0])],np.full(8,tmin0),np.full(8,tmax)): continue
                    rig+=1
                    if not robust_ok(TS,B,p,[0.7*m0,1.3*m0],Fw0,eps): continue
                    rob+=1
                    if clear_ok(A,B,p,eps): clr+=1
            k=f'{Hm}_{eps}_hc{hc:g}'
            out[k]=[round(100*v/n,1) for v in (rig,rob,clr)]+[n]; print(k,out[k],flush=True)
json.dump(out,open('res_wall.json','w'),indent=1)
