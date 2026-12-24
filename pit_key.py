import sys
from pit import *
Hm=int(sys.argv[1]); h=5.; hc=5.
xs=np.arange(-fx+h/2, fx, h); ys=np.arange(-fy+h/2, fy, h)
A,B,C=make(Hm); TS=tilt_set(A,C)
for P_,Wd,T,S in [(0,0,0,1),(1,0,0,1),(1,1,0,1),(1,1,1,1)]:
    masses=[0.7*m0,1.3*m0] if P_ else [m0]
    Fw=Fw0 if Wd else 0; AL=TS if T else [A]; eps=0.03 if S else None
    n=0
    for x in xs:
        for y in ys:
            n+=point_ok(AL,B,np.array([x,y,zs(x,y)+hc]),masses,Fw,eps)
    print(Hm,(P_,Wd,T,S),n,round(100*n/(len(xs)*len(ys)),1),flush=True)
