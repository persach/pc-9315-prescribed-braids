"""Full braid of a certified anchor by a polygon in C* x (C minus {0,1})."""
import numpy as np
from bounds import check,mag,norm

def polygon(C,N=1024):
    # dyadic u, counterclockwise quadrants using (1+iu)/(1-iu)
    M=C.shape[1]//2
    k=np.arange(-M,M+1)
    u=(np.arange(N)+.25)/N
    t=(1-u*u+2j*u)/(1+u*u)
    z=np.concatenate((t,1j*t,-t,-1j*t))
    x,y=np.zeros((2,len(z)),complex)
    for j in range(2*M,-1,-1):
        x=x*z+C[0,j]
        y=y*z+C[1,j]
    for j in range(M):
        x*=z.conj()
        y*=z.conj()
    # Either endpoint bounds the entire parameter cell.
    check(norm(C)<30 and M<=500,'Horner')
    E=2.01/N*np.max(mag(k*C).sum(axis=1))+2e-6
    scale=2**28
    def grid(a):
        return (np.rint(a.real*scale)+1j*np.rint(a.imag*scale))/scale
    x=grid(x); y=grid(y)
    check(np.min(abs(x))>2*E,'x polygon')
    w=grid(y/x)
    check(np.max(abs(w*x-y))<1e-6 and np.max(abs(w))<100,'chart')
    B=((1+abs(w))*E+2e-6)/(abs(x)-E)
    check(np.min(np.minimum(abs(w),abs(w-1))-2*B)>1e-5,'w polygon')
    def word(v,second):
        pts=[(int(q.real*scale),int(q.imag*scale)) for q in v]
        check(all(Y!=0 for X,Y in pts),'ray endpoint')
        letters=[]
        for (X,Y),(U,V) in zip(pts,pts[1:]+pts[:1]):
            if Y*V>=0: continue
            num=X*V-Y*U; den=V-Y
            if num*den<0: letters.append('a' if Y>0 else 'A')
            if second and (num-scale*den)*den>0: letters.append('b' if Y<0 else 'B')
        return ''.join(letters)
    def cyclic(s):
        a=[]
        for x in s:
            if a and a[-1]==x.swapcase():a.pop()
            else:a.append(x)
        while len(a)>1 and a[0]==a[-1].swapcase():
            a=a[1:-1]
        return min((''.join(a[j:]+a[:j]) for j in range(len(a))),default='')
    s=word(x,False); w0=word(w,True).translate(str.maketrans('abAB','baBA'))
    return s.count('a')-s.count('A'), w0, cyclic(w0)

def separation(X,g):
    M=X.shape[2]//2
    def ball(a):
        return a[0],norm(a[1:])+3.e-5
    def lower(a):
        c,r=ball(a)
        return abs(c)-r
    v=2*X[:,0]-X[:,1]
    trans=min(lower(v[:,j].real) for j in [M-g,M+g]) if g else 1.
    consecutive=max(min(lower(X[:,0,i]),lower(X[:,0,i+1])) for i in range(M-4,M+4))
    check(trans>.1 and consecutive>.002,'reconstruction or relative period')
    x,r=ball(X[:,0,M]); y,s=ball(X[:,1,M])
    orient=(x*y.conjugate()).imag
    d=r*abs(y)+s*abs(x)+r*s
    return np.array([trans,consecutive,orient-d,orient+d,abs(x)-abs(y)-r-s])

def joined(P,Q):
    # One predictor at each end of adjacent intervals.
    a,b=P.shape[1]//2,Q.shape[1]//2
    k=max(a,b)
    return norm(np.pad(P,((0,0),(k-a,k-a)))-np.pad(Q,((0,0),(k-b,k-b))))+1e-11
