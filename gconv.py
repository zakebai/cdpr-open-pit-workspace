import json, numpy as np
from pitlib import *
out={}
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C)
    for eps in (0.03,0.05):
        r={'rob':[],'clr':[]}
        for h in (10,5,2.5,1.25):
            xs=np.arange(-fx+h/2,fx,h); ys=np.arange(-fy+h/2,fy,h); a=b=0
            for x in xs:
                for y in ys:
                    p=np.array([x,y,5.])
                    if robust_ok(TS,B,p,MI,Fw0,eps):
                        a+=1; b+=clear_ok(A,B,p,eps)
            n=len(xs)*len(ys); r['rob'].append(100*a/n); r['clr'].append(100*b/n)
        out[f'{Hm}_{eps}']=r; print(Hm,eps,r,flush=True)
json.dump(out,open('res_gconv.json','w'),indent=1)
