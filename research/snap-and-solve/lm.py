import sys, numpy as np, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import *
import scipy.sparse as sp

def build(n,m,p,r):
    T=tensorT(n,m,p); A,B,C=n*m,m*p,n*p
    idx=np.array([(a,b,c) for a in range(A) for b in range(B) for c in range(C)])
    return T,A,B,C,idx

def F_and_J(U,V,W,T,idx,r,A,B,C):
    a,b,c=idx[:,0],idx[:,1],idx[:,2]
    R=np.einsum('ra,rb,rc->abc',U,V,W)-T
    F=R[a,b,c]
    E=len(idx)
    rows=np.repeat(np.arange(E),r)
    rr=np.tile(np.arange(r),E)
    # dF/dU[r,a] = V[r,b]W[r,c]
    vU=(V[:,b]*W[:,c]).T.ravel(); cU=rr*A+np.repeat(a,r)
    vV=(U[:,a]*W[:,c]).T.ravel(); cV=r*A+rr*B+np.repeat(b,r)
    vW=(U[:,a]*V[:,b]).T.ravel(); cW=r*A+r*B+rr*C+np.repeat(c,r)
    N=r*(A+B+C)
    J=sp.csr_matrix((np.concatenate([vU,vV,vW]),(np.concatenate([rows]*3),np.concatenate([cU,cV,cW]))),shape=(E,N))
    return F,J

def pack(U,V,W): return np.concatenate([U.ravel(),V.ravel(),W.ravel()])
def unpack(z,r,A,B,C):
    return z[:r*A].reshape(r,A), z[r*A:r*A+r*B].reshape(r,B), z[r*A+r*B:].reshape(r,C)

def lm(z, n,m,p,r, mu=0.0, iters=50, fixed=None, lam=1e-6, verbose=True, real=False):
    T,A,B,C,idx=build(n,m,p,r)
    N=len(z)
    free=np.ones(N,bool) if fixed is None else ~fixed
    for it in range(iters):
        U,V,W=unpack(z,r,A,B,C)
        F,J=F_and_J(U,V,W,T,idx,r,A,B,C)
        J=J[:,free].toarray()
        if real:
            Jr=J.real; Fr=F.real
            g=Jr.T@Fr; H=Jr.T@Jr
            cost=Fr@Fr
        else:
            # realified: vars (x,y), z=x+iy
            Jx=np.vstack([J.real, J.imag]); Jy=np.vstack([-J.imag, J.real])
            Jfull=np.hstack([Jx,Jy]); Ffull=np.concatenate([F.real,F.imag])
            nf=free.sum()
            yv=z[free].imag
            if mu>0:
                P_=np.hstack([np.zeros((nf,nf)), np.sqrt(mu)*np.eye(nf)])
                Jfull=np.vstack([Jfull,P_]); Ffull=np.concatenate([Ffull,np.sqrt(mu)*yv])
            g=Jfull.T@Ffull; H=Jfull.T@Jfull; cost=Ffull@Ffull
        res=np.abs(F).max()
        if verbose and (it%5==0 or it==iters-1): print(f'  it{it} maxres={res:.3e} cost={cost:.3e} maxIm={np.abs(z.imag).max():.3e} lam={lam:.1e}',flush=True)
        if res<1e-14 and (real or mu==0): break
        while True:
            step=-np.linalg.solve(H+lam*np.eye(len(H)), g)
            if real:
                zn=z.copy(); zn[free]=z[free]+step
            else:
                nf=free.sum(); zn=z.copy(); zn[free]=z[free]+step[:nf]+1j*step[nf:]
            U2,V2,W2=unpack(zn,r,A,B,C)
            F2=(np.einsum('ra,rb,rc->abc',U2,V2,W2)-T)[idx[:,0],idx[:,1],idx[:,2]]
            if real: c2=F2.real@F2.real
            else:
                c2=F2.real@F2.real+F2.imag@F2.imag + (mu*np.sum(zn[free].imag**2) if mu>0 else 0)
            if c2<cost: z=zn; lam=max(lam/3,1e-15); break
            lam*=10
            if lam>1e8: return z, res
    return z, res
