import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lm import *
K='src/main/resources/catalog/schemes/known/section4/4x4x4-r48-kaporin_2024-8a17320.json'
d,U,V,W=load(K); n,m,p=d['n']; r=48
z=pack(U,V,W)
t=time.time()
z,res=lm(z,n,m,p,r,mu=0,iters=10)
print('polish',res,time.time()-t,flush=True)
np.save('kap_polished.npy',z)
for mu in [1e-4,1e-3,1e-2,1e-1,1,10,100]:
    z,res=lm(z,n,m,p,r,mu=mu,iters=40,verbose=False)
    print(f'mu={mu} res={res:.3e} maxIm={np.abs(z.imag).max():.3e}',flush=True)
    np.save(f'kap_mu{mu}.npy',z)
