import json, numpy as np
from pit2 import *
from pitlib import ffrac, T
q=0.5*1.225*25**2; Cd=1.2; d=0.04
out={}
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C)
    Fd=[]
    for x in np.linspace(-fx,fx,15):
        for y in np.linspace(-fy,fy,5):
            l,_,_,_,_=ik(A,B,np.array([x,y,5.])); Fd.append(0.5*q*Cd*d*l.sum())
    Fd=max(Fd)
    r={'cable_drag_bound_kN':round(Fd/1000,1),'Fw_total_kN':round((Fw0+Fd)/1000,1)}
    r['gf_with_drag']=ffrac(T(TS,B,Fw=Fw0+Fd))
    out[Hm]=r; print(Hm,r,flush=True)
json.dump(out,open('res_drag.json','w'),indent=1)
