import json, numpy as np
from pitlib import *
out={}
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C); r={}
    for e in (2.5,2.75,2.97,3.0,3.03,3.25,3.5,4.0,4.5,5.0):
        r[e]=round(ffrac(T(TS,B,eps=e/100)),2)
    out[Hm]=r; print(Hm,r,flush=True)
json.dump(out,open('res_eps.json','w'),indent=1)
