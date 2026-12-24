import numpy as np
from scipy.optimize import linprog
g0 = 9.81
TOW = np.array([[1,1],[-1,1],[-1,-1],[1,-1]])

def geom(L, W, H, d, pl, pw, ph, zbase=0.0):
    A = np.zeros((3,8)); B = np.zeros((3,8))
    for j,(sx,sy) in enumerate(TOW):
        A[:,2*j]   = [sx*(L-d), sy*W, H]
        A[:,2*j+1] = [sx*L, sy*(W-d), H]
        B[:,2*j]   = [sx*pl, -sy*pw, ph]
        B[:,2*j+1] = [-sx*pl, sy*pw, -ph]
    C = np.array([[sx*L, sy*W, zbase] for sx,sy in TOW]).T
    return A, B, C

def tilt(A, C, G):
    """G: 4x2 tilt angles (rad), [outward x, outward y] per mast."""
    A2 = A.copy()
    for j,(sx,sy) in enumerate(TOW):
        a, b = G[j]
        Ry = np.array([[np.cos(a),0,sx*np.sin(a)],[0,1,0],[-sx*np.sin(a),0,np.cos(a)]])
        Rx = np.array([[1,0,0],[0,np.cos(b),sy*np.sin(b)],[0,-sy*np.sin(b),np.cos(b)]])
        Rt = Ry@Rx
        for i in (2*j, 2*j+1):
            A2[:,i] = C[:,j] + Rt@(A[:,i]-C[:,j])
    return A2

def rotzyx(phi, th, psi):
    cz,sz=np.cos(phi),np.sin(phi); cy,sy=np.cos(th),np.sin(th); cx,sx=np.cos(psi),np.sin(psi)
    Rz=np.array([[cz,-sz,0],[sz,cz,0],[0,0,1]]); Ry=np.array([[cy,0,sy],[0,1,0],[-sy,0,cy]]); Rx=np.array([[1,0,0],[0,cx,-sx],[0,sx,cx]])
    return Rz@Ry@Rx

def ik(A, B, p, R=np.eye(3)):
    Bw = R@B
    Lv = A - (p[:,None] + Bw)
    l = np.linalg.norm(Lv, axis=0)
    u = Lv/l
    W = np.vstack([u, np.cross(Bw.T, u.T).T])
    lh = np.linalg.norm(Lv[:2], axis=0)
    return l, lh, u, W, Bw

def tilt_set(A, C, deg=1.0, extra=False):
    r = np.deg2rad(deg)
    S = [A]
    for j in range(4):
        for dd in range(2):
            for sg in (1,-1):
                G = np.zeros((4,2)); G[j,dd] = sg*r; S.append(tilt(A,C,G))
    for sg in (1,-1):
        S.append(tilt(A,C,sg*r*np.ones((4,2))))
    return S

def wind_vertices(masses, Fw):
    r = Fw/np.cos(np.pi/8) if Fw>0 else 0
    out=[]
    for m in masses:
        if Fw==0:
            out.append(np.array([0,0,m*g0,0,0,0.]))
        else:
            for a in np.arange(8)*np.pi/4+np.pi/8:
                F = r*np.array([np.cos(a),np.sin(a),0])
                out.append(np.r_[np.array([0,0,m*g0])-F, 0,0,0])
    return out

def feasible(W, w, lb, ub):
    sc = ub.max()
    res = linprog(np.zeros(W.shape[1]), A_eq=W, b_eq=w/sc, bounds=list(zip(lb/sc, ub/sc)), method='highs')
    if res.status == 0:
        t = res.x
        return np.linalg.norm(W@t - w/sc) < 1e-6
    return False

from itertools import combinations
_SUBS = list(combinations(range(8),5))
def normals(W):
    N=[]
    for S in _SUBS:
        M=W[:,S].T  # 5x6
        _,sv,Vt=np.linalg.svd(M)
        if sv[-1] < 1e-9*sv[0]: continue
        N.append(Vt[-1])
    return np.array(N)
def feasible_many(W, ws, lb, ub, tol=1e-7):
    """ws: list/array of wrenches. Returns True if all feasible. Zonotope facet test, LP fallback near boundary."""
    ws=np.atleast_2d(np.array(ws)); sc=ub.max()
    c=(lb+ub)/2/sc; r=(ub-lb)/2/sc
    N=normals(W)
    NW=N@W                       # k x 8
    supp=np.abs(NW)@r            # k
    d=(ws/sc - (W@c))@N.T        # m x k
    marg=(supp[None,:]-np.abs(d)).min(axis=1)/np.maximum(1,np.abs(supp).max())
    for i,mg in enumerate(marg):
        if mg < -1e-6: return False
        if mg < 1e-6:
            if not feasible(W, ws[i], lb, ub): return False
    return True
