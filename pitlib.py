import sys, json, itertools, numpy as np, time
from pit2 import *
XC=fx-2.25; YC=fy-0.75   # clearance rectangle (platform corners), verified separately
def ffrac(test, ny=41, tol=0.02, clip=False):
    ys=np.linspace(-fy,fy,ny); wid=[]
    for y in ys:
        if clip and abs(y)>YC: wid.append(0); continue
        if not test(0.0,y): wid.append(0.0); continue
        if test(fx,y): w=fx
        else:
            lo,hi=0.0,fx
            while hi-lo>tol:
                mid=(lo+hi)/2
                if test(mid,y): lo=mid
                else: hi=mid
            w=(lo+hi)/2
        if clip: w=min(w,XC)
        wid.append(2*w)
    if clip:  # integrate exactly to the clipped y edges
        yy=np.linspace(-YC,YC,ny); 
        return None
    return 100*np.trapezoid(wid,ys)/(4*fx*fy)
def ffrac_clip(test, ny=41, tol=0.02):
    ys=np.linspace(-YC,YC,ny); wid=[]
    for y in ys:
        if not test(0.0,y): wid.append(0.0); continue
        if test(XC,y): wid.append(2*XC); continue
        lo,hi=0.0,XC
        while hi-lo>tol:
            mid=(lo+hi)/2
            if test(mid,y): lo=mid
            else: hi=mid
        wid.append(lo+hi)
    return 100*np.trapezoid(wid,ys)/(4*fx*fy)
def grid5(test,h=5.):
    xs=np.arange(-fx+h/2,fx,h); ys=np.arange(-fy+h/2,fy,h)
    return 100*np.mean([[test(x,y) for x in xs] for y in ys])
MI=[0.7*m0,1.3*m0]
def T(AL,B,masses=MI,Fw=Fw0,eps=0.03,ori=None,rps=None,hc=5.):
    return lambda x,y: robust_ok(AL,B,np.array([x,y,zs(x,y)+hc]),masses,Fw,eps,ori,rps)
