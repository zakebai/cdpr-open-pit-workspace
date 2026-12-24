import numpy as np, itertools, sys, time
from cdpr import *
D=100.; cx,cy=140.,90.; al=np.deg2rad(55)
fx=cx-D/np.tan(al); fy=cy-D/np.tan(al)
def zs(x,y): return min(D, max(0, max(abs(x)-fx, abs(y)-fy))*np.tan(al))
rho=6.24; m0=50000.; tmin0=0.02*m0*g0; tmax=250e3
Fw0=0.5*1.225*1.2*24*25**2
def make(Hm):
    A,B,C=geom(150,100,D+Hm,12.5,4,2.5,1.5,zbase=D)
    return A,B,C
def point_ok(A_list,B,p,masses,Fw,eps,with_mass=True):
    for A in A_list:
        l,lh,u,W,_=ik(A,B,p)
        if eps is None:
            lb=np.full(8,tmin0); madd=0
        else:
            lb=np.maximum(tmin0, rho*g0*lh/(8*eps)); madd=0.5*rho*l.sum()
        if np.any(lb>tmax): return False
        for w in wind_vertices([m+madd for m in masses],Fw):
            if not feasible(W,w,lb,np.full(8,tmax)): return False
    return True
if __name__=='__main__':
    h=5.; hc=5.
    xs=np.arange(-fx+h/2, fx, h); ys=np.arange(-fy+h/2, fy, h)
    print(len(xs),len(ys),fx,fy)
    for Hm in (50,100):
        A,B,C=make(Hm); TS=tilt_set(A,C)
        res={}
        for P_,Wd,T,S in itertools.product([0,1],repeat=4):
            masses=[0.7*m0,1.3*m0] if P_ else [m0]
            Fw=Fw0 if Wd else 0
            AL=TS if T else [A]
            eps=0.03 if S else None
            n=0
            for x in xs:
                for y in ys:
                    p=np.array([x,y,zs(x,y)+hc])
                    n+=point_ok(AL,B,p,masses,Fw,eps)
            res[(P_,Wd,T,S)]=100*n/(len(xs)*len(ys))
            print(Hm,(P_,Wd,T,S),round(res[(P_,Wd,T,S)],1),flush=True)
