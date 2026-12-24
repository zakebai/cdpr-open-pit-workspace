import json,numpy as np
from cdpr import *
def geom_par(L=6,W=4,H=6,d=.5,pl=.8,pw=.5,ph=.3):
    A=np.zeros((3,8));B=np.zeros((3,8))
    for j,(sx,sy) in enumerate(TOW):
        A[:,2*j]=[sx*L,sy*W+d,H]; A[:,2*j+1]=[sx*L,sy*W-d,H]
        B[:,2*j]=[sx*pl,sy*pw,ph]; B[:,2*j+1]=[sx*pl,sy*pw,-ph]
    return A,B
Ac,Bc,_=geom(6,4,6,.5,.8,.5,.3); Ap,Bp=geom_par()
O={'zero':[[0,0,0]],'yaw':[[0,0,0],[.3,0,0],[-.3,0,0]],'rp':[[0,0,0],[0,.1,0],[0,-.1,0],[0,0,.1],[0,0,-.1]]}
O['all']=O['yaw']+O['rp'][1:]
lb=np.full(8,100.);ub=np.full(8,15000.); w=[np.array([0,0,500*g0,0,0,0])]
xs=-6+12/40*(np.arange(40)+.5); ys=-4+8/27*(np.arange(27)+.5); zz=5.5/11*(np.arange(11)+.5)
out={}
for lab,(A,B) in (('crossed',(Ac,Bc)),('parallel',(Ap,Bp))):
    M={k:np.zeros((11,27,40),bool) for k in O}
    for iz,z in enumerate(zz):
        for iy,y in enumerate(ys):
            for ix,x in enumerate(xs):
                p=np.array([x,y,z]); ok={}
                for o in O['all']:
                    _,_,_,W,_=ik(A,B,p,rotzyx(*o)); ok[tuple(o)]=feasible_many(W,w,lb,ub)
                for k in O: M[k][iz,iy,ix]=all(ok[tuple(o)] for o in O[k])
    out[lab]={k:[round(528*v.mean(),1),round(100*v.mean(),1)] for k,v in M.items()}
    out[lab+'_byz']={k:[round(100*v[i].mean(),1) for i in range(11)] for k,v in M.items()}
    print(lab,out[lab],flush=True)
json.dump(out,open('res_ori.json','w'),indent=1)
