"""Numerical predictor only. Public certificate uses its actual output as arbitrary polynomials."""
from seed import *
from numpy.polynomial.chebyshev import chebvander

def nodes(d):
    return np.cos(np.arange(d+1)*pi/d)

def fit(D):
    d=len(D)-1
    V=chebvander(nodes(d),d)
    return np.linalg.solve(V,D.reshape(d+1,-1)).reshape(D.shape)

def evaluate(P,z):
    return (chebvander([z],len(P)-1)@P.reshape(len(P),-1)).reshape(P.shape[1:])

def center(key,t0,K):
    C,g=initialize(key,K)
    for w in np.linspace(0,t0,1+max(1,int(np.ceil(abs(t0)/.005)))):
        C=solve(C,g,w)
    return C,g

def extend(C,g,w,M):
    K=C.shape[1]//2
    j=free(K,g)
    B=np.linalg.inv(parts(C,w)[1][np.ix_(j,j)])
    Z=np.pad(C,((0,0),(M-K,M-K)))
    ix=np.arange(-M,M+1)
    H=abs(ix)>K
    for _ in range(24):
        R=edges(sample(Z,2048))
        F=weight(one)@modes(R/abs(R)**3,M)
        G=flat((Z*(ix+w)**2-F)[:,~H])
        dz=np.zeros_like(G)
        dz[j]=B@G[j]
        Z[:,~H]-=unpack(dz)
        Z[:,H]=F[:,H]/(ix[H]+w)**2
    return Z

def make(key,t0,h,K,M,p,d=7,mid=None):
    if mid is None: mid=center(key,t0,min(30 if key=="E" else 42,K))
    base,g=mid
    X=[]; Y=[]
    for t in nodes(p):
        w=t0+h*t
        C=base
        for u in np.linspace(t0,w,1+max(1,int(np.ceil(abs(w-t0)/.004))))[1:]:
            C=solve(C,g,u)
        D=C
        small=C.shape[1]//2
        k=min(K,max(small,int(M*.20)))
        if k>small:
            D=np.pad(C,((0,0),(k-small,k-small)))
            D=solve(D,g,w)
        Z=extend(D,g,w,M)
        r=edges(sample(Z,2048))
        s=1/abs(r); u=r*s
        X.append(Z)
        Y.append(np.array([modes(v,M) for v in (s,u,s**2,u*s**2,s**3,u*u*s**3)]))
    X=fit(np.array(X)); Y=fit(np.array(Y))
    if key=='C':
        X=X.real.astype(complex);Y=Y.real.astype(complex)

    Y[abs(Y)<2e-17]=0
    # S is real in the time variable
    S=Y[:,0]
    S[:]=(S+S[:,:,::-1].conj())/2
    j=free(K,g)
    A=[]
    for t in nodes(d):
        a,b=evaluate(Y[:,4:],t)
        D=matrix(-.5*a,-1.5*b,K,K,t0+h*t)
        A.append(np.linalg.inv(D[np.ix_(j,j)]))
    return X,Y,fit(np.array(A)),g,t0,h
