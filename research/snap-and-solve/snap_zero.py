import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from lm import *
from fractions import Fraction
np.random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 0); OUT=sys.argv[3] if len(sys.argv)>3 else 'out'
z=np.load(sys.argv[1]).real.astype(float); r=48
T,A,B,C,idx=build(4,4,4,r)
N=len(z); fixed=np.zeros(N,bool); vals={}
DENS=[1,2,4]
ZEROFIRST=True
def nearest(x):
    best=None
    for D in DENS:
        q=round(x*D)/D
        cand=(abs(x-q),D,q)
        if best is None or cand[0]<best[0]-1e-12: best=cand
    return best
step=0
while True:
    U,V,W=unpack(z,r,A,B,C)
    F,J=F_and_J(U,V,W,T,idx,r,A,B,C)
    Jf=J[:,~fixed].toarray()
    u,s,vt=np.linalg.svd(Jf,full_matrices=True)
    rank=(s>1e-9*s[0]).sum(); k=Jf.shape[1]-rank
    if k==0: break
    Nb=vt[rank:].T  # free x k
    freeidx=np.where(~fixed)[0]
    mob=np.linalg.norm(Nb,axis=1)
    best=None
    for j,i in enumerate(freeidx):
        if mob[j]<1e-6: continue
        d,D,q=(abs(z[i]),1,0.0) if ZEROFIRST else nearest(z[i])
        score=(d/mob[j])*(1+0.5*np.log2(D))*(1+np.random.rand()*0.1)
        if best is None or score<best[0]: best=(score,i,q,d)
    _,i,q,d=best
    z2=z.copy(); z2[i]=q; fixed[i]=True
    z2,res=lm(z2,4,4,4,r,iters=30,fixed=fixed,verbose=False,real=True)
    if res>1e-12:
        print(f'step{step} FAIL fixing {i} to {q} (d={d:.3g}) res={res:.2e}; unfix and blacklist',flush=True)
        fixed[i]=False; z[i]=z[i]  # keep z
        # blacklist by perturbing score: mark as fixed-temporarily not allowed
        DENS_save=None
        break
    z=z2; vals[i]=q; step+=1
    if step%10==0: print(f'step{step} k={k} fixed {i}->{q} d={d:.3g} res={res:.2e}',flush=True)
np.save(OUT+'_z.npy',z); np.save(OUT+'_fixed.npy',fixed)
print('done steps',step,'nullity 0' if k==0 else 'stopped')
# check remaining free coords near rationals
free=np.where(~fixed)[0]
nearr=[(i,z[i],Fraction(z[i]).limit_denominator(64)) for i in free]
bad=[(i,x,f) for i,x,f in nearr if abs(x-float(f))>1e-10]
print('free',len(free),'not near den<=64 rational:',len(bad))
print(bad[:10])
