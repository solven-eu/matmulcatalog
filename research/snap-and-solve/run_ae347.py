import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lm import *
K='src/main/resources/catalog/schemes/known/section7/3x4x7-r63-alphaevolve-0595447.json'
d,U,V,W=load(K); n,m,p=d['n']; r=63
z=pack(U,V,W)
for mu in [1e-3,1e-2,1e-1,1,10]:
    z,res=lm(z,n,m,p,r,mu=mu,iters=40,verbose=False)
    print(f'mu={mu} res={res:.3e} maxIm={np.abs(z.imag).max():.3e}',flush=True)
np.save('ae347_real.npy',z)
