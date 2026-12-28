"""Heuristics only. Velocities and positions use complex planar coordinates."""
import numpy as np
from math import pi

def trajectory(key, n=4096):
    if key=='E':
        # M8 (arXiv 1312.7002), bodies (-1,1,0).
        v=0.3471128135672417+0.532726851767674j
        z=np.array([2.,1.,0.,-3*v],complex)
        T=6.3250
    else:
        if key=='I':
            U,v,w,H=1.9220760721223396,0.74206863216708119,-0.30564411208436659,8.3475092473954735
            u,d=1j,w
        elif key=='C':
            U,v,w,H=2.3527069445752331,0.80351043205224859,0.50802192181778072,10.331204626817177
            u,d=1,1j*w
        z=np.array([U+u,U-u,-1.5j*v+d,-1.5j*v-d])
        T=2*H
    h=T/n
    def rhs(z):
        x,y,a,b=z
        f=x/abs(x)**3
        g=y/abs(y)**3
        t=(y-x)/abs(y-x)**3
        return h*np.array([a,b,-2*f-g+t,-f-2*g-t])
    X=[]
    for j in range(n):
        X.append(z[:2])
        a=rhs(z); b=rhs(z+a/2); c=rhs(z+b/2); d=rhs(z+c)
        z=z+(a+2*b+2*c+d)/6
    return np.array(X).T*(2*pi/T)**(2/3)

def sample(C,L):
    n=C.shape[-1]//2
    return np.fft.ifft(np.roll(np.pad(C,((0,0),(0,L-2*n-1))),-n,axis=1),axis=1,norm="forward")
def modes(X,n):
    return np.fft.fft(X,axis=1,norm="forward")[:,np.arange(-n,n+1)]
def flat(X):
    return np.r_[X.real.ravel(),X.imag.ravel()]
def unpack(x):
    re,im=x.reshape(2,2,-1)
    return re+1j*im
def edges(x):
    return np.array([x[0],x[1],x[1]-x[0]])
def weight(m):
    a,b,c=m
    return np.array([[a+b,c,-c],[b,a+c,b]])
one=np.ones(3)
def initialize(key,N):
    x=modes(trajectory(key),N)
    g=1 if key=='E' else 2
    a,b=np.angle(x[0,N-g]),np.angle(x[0,N+g])
    x*=np.exp(-1j*((a+b)/2+np.arange(-N,N+1)*(b-a)/(2*g)))
    x[0,N-g]=x[0,N-g].real
    x[0,N+g]=x[0,N+g].real
    if key=="C": return x.real.astype(complex),0
    return x,g
def free(N,g):
    if g==3:
        ix=free(N,2)
        return ix[ix!=3*(2*N+1)+N]
    if g==0: return np.arange(2*(2*N+1))
    return np.delete(np.arange(4*(2*N+1)),[2*(2*N+1)+N-g,2*(2*N+1)+N+g])
def matrix(c,d,K,J,w,m=one,diag=True):
    # df(r)[v] = c*v + d*conjugate(v)
    a=np.arange(-K,K+1); b=np.arange(-J,J+1)
    t=c.shape[1]//2
    u=a[:,None]-b[None,:]+t
    v=a[:,None]+b[None,:]+t
    W=weight(m)
    mats=[]
    for mat,ind in [(c,u),(d,v)]:
        P,Q,R=mat[:,ind]
        mats.append(np.block([[W[0,0]*P-W[0,2]*R,W[0,1]*Q+W[0,2]*R],
                              [W[1,0]*P-W[1,2]*R,W[1,1]*Q+W[1,2]*R]]))
    U,V=mats
    if diag:
        j=np.arange(2*K+1)
        for l in (0,1):
            U[j+(2*K+1)*l,j+J-K+(2*J+1)*l]-=(a+w)**2
    return np.block([[-(U+V).real,(U-V).imag],[-(U+V).imag,-(U-V).real]])
def parts(C,w,m=one,L=2048):
    N=C.shape[1]//2
    r=edges(sample(C,L))
    s=1/np.abs(r)
    F=C*(np.arange(-N,N+1)+w)**2-weight(m)@modes(r*s**3,N)
    c=modes(-0.5*s**3,2*N)
    d=modes(-1.5*r**2*s**5,2*N)
    return flat(F),matrix(c,d,N,N,w,m)
def solve(C,g,w=0,m=one,show=False):
    N=C.shape[1]//2
    idx=free(N,g)
    X=flat(C)
    for it in range(12):
        F,M=parts(unpack(X),w,m)
        A=M[np.ix_(idx,idx)]
        delta=np.linalg.solve(A,F[idx])
        if show:print(it,'res',max(abs(F)),'step',max(abs(delta)))
        if np.max(abs(delta))<1e-11:
            return unpack(X)
        X[idx]-=delta
    raise ValueError("Newton failed at %r" % w)
def n1(x):
    return np.abs(x.real).sum()+np.abs(x.imag).sum()
