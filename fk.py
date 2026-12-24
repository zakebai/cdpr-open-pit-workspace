import sys, json, numpy as np
from cdpr import *
def lengths(A,B,x):
    R=rotzyx(*x[3:]); return np.linalg.norm(A-(x[:3,None]+R@B),axis=0)
def fk(A,B,l,x0):
    x=x0.copy()
    for it in range(60):
        r=lengths(A,B,x)-l
        J=np.zeros((8,6)); e=1e-7
        for k in range(6):
            dx=np.zeros(6); dx[k]=e; J[:,k]=(lengths(A,B,x+dx)-lengths(A,B,x))/e
        step=np.linalg.lstsq(J,-r,rcond=None)[0]
        a=1.
        while a>1e-4 and np.linalg.norm(lengths(A,B,x+a*step)-l)>np.linalg.norm(r): a/=2
        x=x+a*step
        if np.linalg.norm(step)<1e-12: break
    return x
def run(A,B,C,box,deg=1.,N=200,P=5,seed=0):
    rng=np.random.default_rng(seed); rad=np.deg2rad(deg)
    E={'nom':[],0.01:[],0.05:[],0.1:[]}; Eo=[]
    for k in range(N):
        G=rng.uniform(-rad,rad,(4,2)); At=tilt(A,C,G)
        for q in range(P):
            p=np.array([rng.uniform(*box[0]),rng.uniform(*box[1]),rng.uniform(*box[2])])
            xt=np.r_[p,0,0,0]; l=lengths(At,B,xt)
            xn=fk(A,B,l,xt); E['nom'].append(np.linalg.norm(xn[:3]-p)); Eo.append(np.rad2deg(np.abs(xn[3:]).max()))
            for s in (0.01,0.05,0.1):
                Gm=G+rng.uniform(-np.deg2rad(s),np.deg2rad(s),(4,2))
                xc=fk(tilt(A,C,Gm),B,l,xt); E[s].append(np.linalg.norm(xc[:3]-p))
    st=lambda v: [round(1000*np.mean(v),1),round(1000*np.percentile(v,95),1),round(1000*np.max(v),1)]
    return {str(k):st(v) for k,v in E.items()}|{'ori95_deg':round(float(np.percentile(Eo,95)),2)}
if __name__=='__main__':
    out={}
    A,B,C=geom(6,4,6,.5,.8,.5,.3,zbase=0)
    out['ref']=run(A,B,C,[(-4,4),(-2.5,2.5),(1,5)]); print('ref',out['ref'],flush=True)
    for Hm in (50,100):
        A,B,C=geom(150,100,100+Hm,12.5,4,2.5,1.5,zbase=100)
        out[f'pit{Hm}']=run(A,B,C,[(-60,60),(-15,15),(5,50)]); print(Hm,out[f'pit{Hm}'],flush=True)
    json.dump(out,open('res_fk.json','w'),indent=1)
