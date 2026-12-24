import sys, numpy as np
from cdpr import *
A,B,C=geom(6,4,6,.5,.8,.5,.3,zbase=0)
TS=tilt_set(A,C); m0=500.; Fw0=0.5*1.225*1.2*0.96*25**2
lb=np.full(8,100.); ub=np.full(8,15000.)
def lev(p, Fw=Fw0, TSx=TS, R=np.eye(3)):
    _,_,_,W,_=ik(A,B,p,R)
    if not feasible_many(W,[np.array([0,0,m0*g0,0,0,0])],lb,ub): return 0
    if not feasible_many(W,wind_vertices([350,650],0),lb,ub): return 1
    if not feasible_many(W,wind_vertices([350,650],Fw),lb,ub): return 2
    for At in TSx[1:]:
        _,_,_,Wt,_=ik(At,B,p,R)
        if not feasible_many(Wt,wind_vertices([350,650],Fw),lb,ub): return 3
    return 4
def grid(nx,ny):
    return -6+12/nx*(np.arange(nx)+.5), -4+8/ny*(np.arange(ny)+.5)
if __name__=='__main__':
    nx,ny=int(sys.argv[1]),int(sys.argv[2])
    xs,ys=grid(nx,ny)
    for z in map(float,sys.argv[3:]):
        M=np.array([[lev(np.array([x,y,z])) for x in xs] for y in ys])
        np.save(f'ref_z{z:g}_{nx}.npy',M)
        print(z,nx,[round(100*np.mean(M>=k),1) for k in (1,2,3,4)],flush=True)
