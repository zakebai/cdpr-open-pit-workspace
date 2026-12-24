import numpy as np
from cdpr import *
D=100.; cx,cy=140.,90.; al=np.deg2rad(55)
fx=cx-D/np.tan(al); fy=cy-D/np.tan(al)
def zs(x,y): return min(D, max(0, max(abs(x)-fx, abs(y)-fy))*np.tan(al))
rho=6.24; m0=50000.; tmin0=0.02*m0*g0; tmax=250e3
Fw0=0.5*1.225*1.2*24*25**2
PL,PW,PH=4,2.5,1.5
def make(Hm): return geom(150,100,D+Hm,12.5,PL,PW,PH,zbase=D)
def wverts(masses,Fw,rps=None):
    V=wind_vertices(masses,Fw)
    if rps is None or Fw==0: return V
    out=[]
    for v in V:
        F=-v[:3].copy(); F[2]=0   # wind force (horizontal part)
        for rp in rps:
            vv=v.copy(); vv[3:]-=np.cross(rp,F); out.append(vv)
    return out
def robust_ok(AL,B,p,masses,Fw,eps,ori=None,rps=None):
    oris=ori if ori is not None else [np.zeros(3)]
    for o in oris:
        R=rotzyx(*o)
        for A in AL:
            l,lh,u,W,_=ik(A,B,p,R)
            if eps is None: lb=np.full(8,tmin0); madd=0
            else: lb=np.maximum(tmin0, rho*g0*lh/(8*eps)); madd=0.5*rho*l.sum()
            if np.any(lb>tmax): return False
            if not feasible_many(W,wverts([m+madd for m in masses],Fw,rps),lb,np.full(8,tmax)): return False
    return True
def clear_ok(A,B,p,eps,npts=40,dc=1.0):
    l,_,_,_,Bw=ik(A,B,p)
    Bw=Bw+p[:,None]
    ts=np.linspace(0.02,0.98,npts)
    for c in range(8):
        for t in ts:
            q=Bw[:,c]+t*(A[:,c]-Bw[:,c])
            z=q[2]-(4*eps*l[c]*t*(1-t) if eps else 0)
            if z < zs(q[0],q[1])+dc: return False
    for sx in (-1,1):
        for sy in (-1,1):
            q=p+np.array([sx*PL,sy*PW,-PH])
            if q[2] < zs(q[0],q[1])+dc: return False
    return True
def floor_frac(test, ny=21, tol=0.02):
    """grid-free: bisection along lines y=const from centre outwards (assumes star-shaped in x)."""
    ys=np.linspace(-fy,fy,ny); wid=[]
    for y in ys:
        if not test(0.0,y):
            wid.append(0.0); continue
        if test(fx,y): wid.append(2*fx); continue
        lo,hi=0.0,fx
        while hi-lo>tol:
            mid=(lo+hi)/2
            if test(mid,y): lo=mid
            else: hi=mid
        wid.append(2*(lo+hi)/2)
    return 100*np.trapezoid(wid,ys)/(4*fx*fy)
