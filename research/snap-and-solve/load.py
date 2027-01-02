import json, numpy as np, sys
from fractions import Fraction
def val(x):
    if isinstance(x,list):
        return complex(val(x[0]).real, val(x[1]).real)
    if isinstance(x,str): return complex(float(Fraction(x)))
    return complex(x)
def load(path):
    d=json.load(open(path))
    n,m,p=d['n']
    U=np.array([[val(x) for x in row] for row in d['u']])
    V=np.array([[val(x) for x in row] for row in d['v']])
    W=np.array([[val(x) for x in row] for row in d['w']])
    return d,U,V,W
def tensor(n,m,p):
    T=np.zeros((n*m,m*p,n*p))
    for i in range(n):
        for j in range(m):
            for k in range(p):
                T[i*m+j, j*p+k, i*p+k]=1
    return T
def resid(U,V,W,n,m,p,transW=False):
    T=tensor(n,m,p)
    R=np.einsum('ra,rb,rc->abc',U,V,W)
    return np.abs(R-T).max()
if __name__=='__main__':
    d,U,V,W=load(sys.argv[1])
    print({k:d[k] for k in d if k not in('U','V','W','notes')})
    print(U.shape,V.shape,W.shape)
def tensorT(n,m,p):
    T=np.zeros((n*m,m*p,n*p))
    for i in range(n):
        for j in range(m):
            for k in range(p):
                T[i*m+j, j*p+k, k*n+i]=1
    return T
def resid2(U,V,W,n,m,p):
    R=np.einsum('ra,rb,rc->abc',U,V,W)
    return np.abs(R-tensor(n,m,p)).max(), np.abs(R-tensorT(n,m,p)).max()
