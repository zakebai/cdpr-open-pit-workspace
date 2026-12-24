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
job=sys.argv[1]; out={}
for Hm in (50,100):
    A,B,C=make(Hm); TS=tilt_set(A,C); r={}
    if job=='base':
        for eps in (0.03,0.05):
            r[f'robust_{eps}']=ffrac(T(TS,B,eps=eps)); r[f'clear_{eps}']=ffrac_clip(T(TS,B,eps=eps))
        r['grid10_robust_0.03']=grid5(T(TS,B),10.)
    if job=='oat':
        for k,(m,lab) in enumerate([( [0.7*m0],'35t'),([m0],'50t'),([1.3*m0],'65t')]):
            r['sag_alone_'+lab]=grid5(T([A],B,masses=m,Fw=0))
            r['sag_alone_gf_'+lab]=ffrac(T([A],B,masses=m,Fw=0))
        r['joint_5m']=grid5(T(TS,B)); r['joint_gf']=ffrac(T(TS,B))
        r['payload_alone_5m']=grid5(T([A],B,eps=None,Fw=0)); r['wind_alone_5m']=grid5(T([A],B,masses=[m0],eps=None))
        r['tilt_alone_5m']=grid5(T(TS,B,masses=[m0],Fw=0,eps=None))
    if job=='tilt':
        rad=np.deg2rad(1)
        comb=[tilt(A,C,np.array(s).reshape(4,2)*rad) for s in itertools.product([-1,1],repeat=8)]
        r['n_comb']=len(comb)
        r['comb_5m']=grid5(T(TS+comb,B)); r['comb_gf']=ffrac(T(TS+comb,B))
        for dg in (2,3,5):
            r[f'deg{dg}_gf']=ffrac(T(tilt_set(A,C,dg),B))
    if job=='wind':
        for v in (0,10,15,20,25,30,35):
            r[f'v{v}']=ffrac(T(TS,B,Fw=0.5*1.225*1.2*24*v**2))
        rps=[np.array([sx*0.25*2*PL,sy*0.25*2*PW,sz*0.25*2*PH]) for sx in (-1,1) for sy in (-1,1) for sz in (-1,1)]
        r['moment25_gf']=ffrac(T(TS,B,rps=rps))
        rps2=[np.array([0,0,sz*PH]) for sz in (-1,1)]
        r['momentz_gf']=ffrac(T(TS,B,rps=rps2))
        r['wind2x_gf']=ffrac(T(TS,B,Fw=2*Fw0))
    if job=='ori':
        O=[np.zeros(3),[.3,0,0],[-.3,0,0],[0,.1,0],[0,-.1,0],[0,0,.1],[0,0,-.1]]
        O=[np.array(o,float) for o in O]
        r['ori7_5m']=grid5(T(TS,B,ori=O)); r['ori7_gf']=ffrac(T(TS,B,ori=O))
    out[Hm]=r; print(job,Hm,r,flush=True)
json.dump(out,open(f'res_{job}.json','w'),indent=1)
