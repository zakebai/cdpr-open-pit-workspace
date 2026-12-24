import json, numpy as np
from pit2 import *
def minclr(A,B,p,eps,npts):
    l,_,_,_,Bw=ik(A,B,p); Bw=Bw+p[:,None]; ts=np.linspace(0.02,0.98,npts); m=np.inf
    for c in range(8):
        q=Bw[:,c][:,None]+ts[None,:]*(A[:,c]-Bw[:,c])[:,None]
        z=q[2]-4*eps*l[c]*ts*(1-ts)
        zz=np.array([zs(q[0,k],q[1,k]) for k in range(npts)])
        m=min(m,(z-zz).min())
    return m
out={}
h=2.5; xs=np.arange(-cx+h/2,cx,h); ys=np.arange(-cy+h/2,cy,h)
for Hm in (50,100):
    A,B,C=make(Hm)
    for eps in (0.03,0.05):
        diff=0; n=0; dmax=0
        for x in xs:
            for y in ys:
                for hc in (5.,10.):
                    p=np.array([x,y,zs(x,y)+hc]); n+=1
                    a=minclr(A,B,p,eps,40); b=minclr(A,B,p,eps,400)
                    dmax=max(dmax,a-b); diff+=(a>=1)!=(b>=1)
        out[f'{Hm}_{eps}']={'n':n,'class_changes':int(diff),'max_overestimate_m':round(float(dmax),3)}
        print(Hm,eps,out[f'{Hm}_{eps}'],flush=True)
json.dump(out,open('res_clr.json','w'),indent=1)
