"""Computer-assisted estimates, Wiener l1 of real and imaginary parts."""
import numpy as np
from seed import flat, weight, matrix, free, one, edges


def check(ok,why):
    if not ok:
        raise ArithmeticError(why)
def mag(z):
    return abs(z.real)+abs(z.imag)
def norm(z):
    return mag(z).sum()
def adj(X):
    return X[:,::-1].conj()
def split(X):
    # For overlaps <= 1024, every real/imaginary subtotal of H*H is exact.
    e=np.frexp(np.max(mag(X),axis=1))[1]
    scale=np.ldexp(np.ones(len(e)),20-e)[:,None]
    check(np.all(np.isfinite(scale)) and np.min(scale)>0,"split scaling")
    H=(np.rint(X.real*scale)+1j*np.rint(X.imag*scale))/scale
    check(np.max(mag(H)*scale)<2**21,"split range")
    return H,X-H
def exact_hi(a,b):
    # Four direct real convolutions of short, scaled integer vectors.
    ac=np.convolve(a.real,b.real); bd=np.convolve(a.imag,b.imag)
    ad=np.convolve(a.real,b.imag); bc=np.convolve(a.imag,b.real)
    return (ac-bd)+1j*(ad+bc)

def product(A,B,T=None,precise=True):
    # Coefficient residual of A B - T in Chebyshev and Laurent modes.
    m=A.shape[1]//2; n=B.shape[1]//2
    P=len(A)+len(B)-1
    Z=np.zeros((P,2*(m+n)+1),complex)
    if T is not None:
        k=T.shape[1]//2
        Z[:len(T),m+n-k:m+n+k+1]=-T
    if precise:
        H,L=split(A); J,Q=split(B)
    na=norm(A); nb=norm(B)
    pad=1.e-250
    if precise:
        pad+=2.e-12*(norm(L)*nb+norm(H)*norm(Q))
    else:pad+=2.e-12*na*nb
    for group in (0,1):
      for i,x in enumerate(A):
        for j,y in enumerate(B):
            if bool(i*j)!=group: continue
            if precise:
                c=exact_hi(H[i],J[j])
                b=np.convolve(L[i],y)+np.convolve(H[i],Q[j])
            else:c=np.convolve(x,y)
            if i*j==0:
                u=Z[i+j]
                u+=c
                if precise:
                    pad+=2e-16*norm(u)
                    u+=b
                    pad+=2e-16*norm(u)
            else:
                if precise:c+=b
                c*=.5
                Z[i+j]+=c
                Z[abs(i-j)]+=c
    # In each row at most 2*P subsequent additions for positive i,j.
    pad+=8.e-16*(P+1)*(norm(A[1:])*norm(B[1:])+norm(Z)+pad)
    if not precise:pad+=1e-12*na*nb
    return Z,pad
def defect(A,B,T):
    Z,pad=product(A,B,T)
    return norm(Z)+pad

def estimates(X,Y,g,t0,h,verbose=False):
    p=len(X)-1; M=X.shape[2]//2
    R=np.array([edges(x) for x in X])
    F=Y[:,3]
    epsF=[]; epsD=[]; Hess=[]; mins=[]; sizeD=[]
    for j in range(3):
        r=R[:,j]; s,u,v,f,a,b=Y[:,:,j].transpose(1,0,2)
        e1=defect(r,s,u)+(2.e-16*norm(X)*norm(s) if j==2 else 0)
        e2=defect(u,adj(u),np.ones((1,1)))
        e3=defect(s,s,v)
        e4=defect(u,v,f)
        e5=defect(v,s,a)
        # B = A U^2. The intermediate has doubled support.
        W,ew=product(u,u,precise=False)
        B,eb=product(W,a,b,precise=False)
        e6=norm(B)+eb+ew*norm(a)
        S,U,V,A=map(norm,(s,u,v,a))
        eta=e2+e1*(2*U+e1)
        check(eta<1.e-4 and s[0,M].real>norm(s[1:,M]),'unit norm / sign')
        ds=S*.501*eta
        du=e1+(U+e1)*.501*eta
        dv=e3+ds*(2*S+ds)
        df0=e4+e1*V+(U+e1)*e3
        df=df0+(norm(f)+df0)*1.501*eta
        da=e5+dv*S+(V+dv)*ds
        db=e6+du*(2*U+du)*A+(U+du)**2*da
        epsF.append(df); epsD.append(.5*da+1.5*db)
        sizeD.append(.5*A+1.5*norm(b)+epsD[-1])
        mins.append(1/(S+ds))
        # Hessian on the real Banach ball radius <= 2e-6.
        S+=ds; U+=du
        check(U*S*2e-6<.0002,'neighborhood')
        U=(U+S*1e-5)*1.001
        S*=1.001
        uf=norm(f)+df; ub=norm(b)+db
        H1=uf*(V+dv)
        H3=ub*S*U
        Hess.append(1.001*(2.25*H1+3.75*H3))
        if verbose:print(j,'defects',' '.join('%.2g'%v for v in (e1,e2,e3,e4,e5,e6)), 'errF %.3g'%df,'S U %.2f %.2f'%(S,U))
    # multiply by k+t0+h*t twice
    def times(Y):
        k=np.arange(-M,M+1)
        G=np.zeros((len(Y)+1,)+Y.shape[1:],complex)
        G[:-1]=Y*(k+t0)
        G[1:]+=Y*(.5*h)
        G[0:len(Y)-1]+=Y[1:]*(.5*h)
        G[1]+=Y[0]*(.5*h)
        return G
    G=times(times(X))
    H=weight(one)@F
    G[:len(H)]-=H
    roundoff=3.e-15*(norm(X*(abs(np.arange(-M,M+1))+abs(t0)+h)**2)+4*norm(F))
    res=norm(G)+roundoff+3*sum(epsF)
    if verbose:print('raw',norm(G),'roundoff',roundoff,'res',res,'Hess',max(Hess),'D',max(sizeD),'epsD',max(epsD))
    return res,5*max(epsD),5*max(Hess),5*max(sizeD),min(mins)

def op(A):
    return abs(A).sum(axis=0).max()
def inverse(X,Y,A,g,t0,h,verbose=False):
    K=(A.shape[1]-(1 if g==3 else 2))//(8 if g else 4)
    M=X.shape[2]//2
    p=len(Y)-1; d=len(A)-1
    idx=free(K,g)
    B=abs(A).sum(axis=0)
    R=op(B)
    # Low-output, high-input columns. Collapse to each frequency using the
    # largest column norm of B over the four real variables there.
    ell=np.zeros(4*(2*K+1))
    ell[idx]=B.sum(axis=0)
    ell=ell.reshape(4,-1).max(axis=0)
    # columns at j and -j, contributions c[k-j] and d[k+j]
    a,b=mag(Y[:,4:]).sum(axis=0)
    ua=.5*(3*np.maximum(a[0],a[1])+2*a[2])
    ub=1.5*(3*np.maximum(b[0],b[1])+2*b[2])
    lh=np.convolve(ell,ua[::-1])+np.convolve(ell[::-1],ub)
    Zh=max(max(lh[:M]),max(lh[-M:]))
    # Polynomial residual I - A(t)D(t). Mesh uniform up to rounding
    # in arccos(t), with a posteriori bound from the squared chord.
    L=p+d; n=3*L
    grid=np.cos(np.arange(n+1)*np.pi/n)
    check(grid[0]==1 and grid[-1]==-1 and np.all(np.diff(grid)<0),'order')
    y=np.sqrt(1-grid*grid)
    check(np.max(abs(y*y+grid*grid-1))<1e-13 and np.all(y>=0),'circle')
    check(np.max(np.diff(grid)**2+np.diff(y)**2)<(1.08/L)**2,'chords')
    V=np.ones((len(grid),max(p,d)+1))
    V[:,1]=grid
    for j in range(2,V.shape[1]):
        V[:,j]=(2*grid)*V[:,j-1]-V[:,j-2]
    # T_i at each stored dyadic node, stable on [-1,1].
    AA=V[:,:d+1]@A.reshape(d+1,-1)
    AB=V[:,:p+1]@Y[:,4:].reshape(p+1,-1)
    FF=V[:,:p+1]@Y[:,3,:,M-K:M+K+1].reshape(p+1,-1)
    I=np.eye(len(idx)); Zl=0.; zm=0.
    for t,ai,ab,ff in zip(grid,AA,AB,FF):
        a,b=ab.reshape(2,3,2*M+1)
        D=matrix(-.5*a,-1.5*b,K,K,t0+h*t)[np.ix_(idx,idx)]
        Zl=max(Zl,op(I-ai.reshape(I.shape)@D))
        mass=np.stack([flat(weight(m)@ff.reshape(3,-1))[idx] for m in np.eye(3)],axis=1)
        zm=max(zm,abs(ai.reshape(I.shape)@mass).sum())
    magD=(K+abs(t0)+h)**2+sum(ua)+sum(ub)
    Zl=1.18*(Zl+1e-10*R*magD+1e-12)
    if verbose:print('low',Zl,'cross',Zh,'R',R)
    zm=1.18*(zm+1e-10*R*4*norm(Y[:,3])+1e-12)
    return R,Zl,Zh,zm
def verify(X,Y,A,g,t0,h,verbose=True,delta=2**-35):
    K=(A.shape[1]-2)//(8 if g else 4)
    M=X.shape[2]//2
    check((2<=len(X)<=25) and 2<=len(A)<=17 and 10<=K<=180 and 2*K<=M<=500,'dimensions')
    width=(8 if g else 4)*K+2
    check(A.shape[1:]==(width,width) and Y.shape==(len(X),6,3,2*M+1),'data')
    check(np.all(X[:,0,[M-g,M+g]].imag==0) and np.all(Y[:,0]==Y[:,0,:,::-1].conj()),'gauge and S')
    if not g:check(np.all(X.imag==0) and np.all(Y.imag==0),"reversible subspace")
    check(abs(t0)+h<.6 and h>0 and g in [0,1,2],'parameters')
    check(max(norm(X),norm(Y))<1e4 and np.isfinite(A).all(),'finite')
    r,e,H,D,mn=estimates(X,Y,g,t0,h,verbose)
    R,zl,zh,zm=inverse(X,Y,A,g,t0,h,verbose)
    tail=1/(K+1-abs(t0)-h)**2
    # Strictly enlarge positive estimates before the comparison solve.
    R*=1.001; tail*=1.001
    b=D*tail*1.001
    zl=1.001*(zl+R*e)+1e-12; zh=1.001*(zh+R*e)+1e-12
    den=.999*((1-zl)*(1-b)-zh*b)
    check(den>.02 and zl<.99 and b<.99,'comparison determinant')
    Q=1.001*max(R,tail*(1+zh))/den
    fh=3*norm(Y[:,3,:,[*range(M-K),*range(M+K+1,2*M+1)]])
    amp=1.002*((zm+tail*(1+zh)*fh)/den+Q*r)
    L=1.002*Q*H*(1+delta)
    Z=1.002*delta*Q*D
    Y0=1.002*(Q*r+delta*amp)
    rad=2*Y0
    score=2*Z+L*rad
    uniq=min(1.99e-6,.98*(1-Z)/L)
    out=dict(K=K,M=M,det=den,Q=Q,res=r,H=H,D=D,amp=amp,rad=rad,score=score,uniq=uniq,sep=mn*.999-1.e-5)
    if verbose:print(' '.join('%s=%.5g'%(k,v) for k,v in out.items()))
    return out
