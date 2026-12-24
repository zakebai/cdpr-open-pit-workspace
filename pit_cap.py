import json, numpy as np
from pit2 import *
out={}
ms=np.arange(5,121,1)*1000.
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C); r={}
    for z in (5,25,50,75,100,105):
        for lab,(eps,Fw,AL) in {'robust':(0.03,Fw0,TS),'rigid_nowind':(None,0,[A])}.items():
            ok=[m for m in ms if robust_ok(AL,B,np.array([0,0,z]),[m],Fw,eps)]
            r[f'{lab}_z{z}']=[min(ok)/1000,max(ok)/1000] if ok else None
    out[Hm]=r; print(Hm,r,flush=True)
json.dump(out,open('res_cap.json','w'),indent=1)
