import json, numpy as np
from pit2 import *
out={}
def cap(AL,B,p,eps=0.03,Fw=Fw0):
    lo,hi=0.,150000.
    if not robust_ok(AL,B,p,[1.],Fw,eps): return 0.
    while hi-lo>200:
        m=(lo+hi)/2
        if robust_ok(AL,B,p,[m],Fw,eps): lo=m
        else: hi=m
    return lo
def cap_min(AL,B,p,eps=0.03,Fw=Fw0):
    # smallest feasible mass (sag needs weight)
    lo,hi=1.,150000.
    if robust_ok(AL,B,p,[lo],Fw,eps): return lo
    if not robust_ok(AL,B,p,[hi],Fw,eps): return None
    while hi-lo>200:
        m=(lo+hi)/2
        if robust_ok(AL,B,p,[m],Fw,eps): hi=m
        else: lo=m
    return hi
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C); r={}
    zl=[5,25,50,75,100,105]
    r['z']=zl
    r['max_mass_centre_t']=[round(cap(TS,B,np.array([0,0,z]))/1000,1) for z in zl]
    r['min_mass_centre_t']=[ (lambda v: None if v is None else round(v/1000,1))(cap_min(TS,B,np.array([0,0,z]))) for z in zl]
    h=10.; xs=np.arange(-cx+h/2,cx,h); ys=np.arange(-cy+h/2,cy,h)
    for lab,masses in (('interval',[35000.,65000.]),('empty15t',[15000.])):
        fr=[]
        for z in zl:
            tot=ok=0
            for x in xs:
                for y in ys:
                    if zs(x,y)+5 > z: continue
                    tot+=1; ok+=robust_ok(TS,B,np.array([x,y,z]),masses,Fw0,0.03)
            fr.append(round(100*ok/max(tot,1),1))
        r['cov_'+lab]=fr
    out[Hm]=r; print(Hm,r,flush=True)
json.dump(out,open('res_height.json','w'),indent=1)
