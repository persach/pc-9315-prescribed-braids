"""Two scalar sign changes near -18/115 turns."""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import json,sys
from pathlib import Path
from predict import *
from bounds import *
from topology import *
w0=-43024368043*2**-38
dw=2**-14
delta=2**-35
def guess(K):
    # Decimal predictor from I26-28.poly of PC-14356.
    U,v,w,H=1.7291685196249666,.7781771569587767,-.28557484585499204,7.964864310221789
    a,b=.05683517415309771,-.03383977831076497
    z=np.array([U+1j,U-1j,-1.5*(a+1j*v)+w+1j*b,-1.5*(a+1j*v)-w-1j*b])
    n=4096
    T=2*H; h=T/n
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
    x=modes(np.array(X).T*(2*pi/T)**(2/3)*np.exp(-2j*pi*w0*np.arange(n)/n),K)
    a,b=np.angle(x[0,K-2]),np.angle(x[0,K+2])
    x*=np.exp(-1j*((a+b)/2+np.arange(-K,K+1)*(b-a)/4))
    x[0,K-2]=x[0,K-2].real
    x[0,K+2]=x[0,K+2].real
    return x
def corrected(C,t,w0):
    K=C.shape[1]//2
    ix=free(K,3)
    X=flat(C)
    X[3*(2*K+1)+K]=t
    for it in range(20):
        F,M=parts(unpack(X),w0)
        A=M[np.ix_(ix,ix)]
        dv=np.linalg.solve(A,F[ix])
        X[ix]-=dv
        if np.max(abs(dv))<2e-12:return unpack(X)
    raise ValueError("bordered Newton failed")
def build(t0,h,K,M,p,d,w0):
    mid=guess(53)
    tt=mid[1,53].imag
    for t in np.linspace(tt,t0,1+max(1,int(np.ceil(abs(tt-t0)/.01))))[1:]:
        mid=corrected(mid,t,w0)
    base=np.pad(mid,((0,0),(K-53,K-53)))
    base=corrected(base,t0,w0)
    X=[]; Y=[]
    for u in nodes(p):
        t=t0+h*u
        C=corrected(base,t,w0)
        Z=extend(C,3,w0,M)
        r=edges(sample(Z,2048))
        s=1/abs(r); v=r*s
        X.append(Z)
        Y.append(np.array([modes(j,M) for j in (s,v,s**2,v*s**2,s**3,v*v*s**3)]))
    X=fit(np.array(X)); Y=fit(np.array(Y))
    X[:,1,M]=X[:,1,M].real
    X[0,1,M]+=1j*t0
    X[1,1,M]+=1j*h
    Y[abs(Y)<2e-17]=0
    S=Y[:,0]
    S[:]=(S+S[:,:,::-1].conj())/2
    if d==0:return X,Y
    j=free(K,3)
    A=[]
    for t in nodes(d):
        a,b=evaluate(Y[:,4:],t)
        D=matrix(-.5*a,-1.5*b,K,K,w0)
        A.append(np.linalg.inv(D[np.ix_(j,j)]))
    return X,Y,fit(np.array(A))

def tensor(t0,h,K,M,p,d,q):
    X0,Y0,A=build(t0,h,K,M,p,d,w0)
    X,Y=[X0],[Y0]
    us=[0]
    for v in nodes(q):
        if abs(v)<.0001:continue
        us.append(v)
        x,y=build(t0,h,K,M,p,0,w0+v*dw)
        X.append(x);Y.append(y)
    def power(P):
        return np.linalg.solve(np.vander(us,q+1,increasing=True),np.array(P).reshape(q+1,-1)).reshape(np.shape(P))
    X,Y=power(X),power(Y)
    Y[abs(Y)<2e-16]=0
    S=Y[:,:,0]
    S[:]=(S+S[:,:,:,::-1].conj())/2
    X[:,:,1,M]=X[:,:,1,M].real
    X[0,0,1,M]+=1j*t0
    X[0,1,1,M]+=1j*h
    X[:,:,0,[M-2,M+2]]=X[:,:,0,[M-2,M+2]].real
    return X,Y,A

def prod(A,B,T=None,precise=True):
    k=(A.shape[2]+B.shape[2]-2)//2
    Z=np.zeros((len(A)+len(B)-1,A.shape[1]+B.shape[1]-1,2*k+1),complex)
    pad=0
    for i,x in enumerate(A):
        for j,y in enumerate(B):
            if i+j and norm(x)*norm(y)<1e-14:
                pad+=norm(x)*norm(y)
                continue
            v,e=product(x,y,T[0] if T is not None and i==j==0 else None,precise and i==j==0)
            if i+j==0:Z[0]=v
            else:
                Z[i+j]+=v
                pad+=2e-14*norm(v)
            pad+=e
    if T is not None and len(T)>1:
        m=T.shape[-1]//2
        Z[1:len(T),:T.shape[1],k-m:k+m+1]-=T[1:]
        pad+=2e-14*norm(T[1:])
    return Z,pad
def err(A,B,T):
    Z,pad=prod(A,B,T)
    return norm(Z)+pad
def kinetic(X):
    a=np.arange(X.shape[-1])-X.shape[-1]//2+w0
    G=np.zeros((len(X)+1,)+X.shape[1:],complex)
    G[:-1]=X*a
    G[1:]+=X*dw
    return G
def residual(X,F):
    G=kinetic(kinetic(X))
    G[:len(F)]-=weight(one)@F
    return G
def estimates2(X,Y):
    M=X.shape[-1]//2
    R=np.stack([X[:,:,0],X[:,:,1],X[:,:,1]-X[:,:,0]],axis=2)
    F=Y[:,:,3]
    epsF=[]; epsD=[]; Hess=[]; mins=[]; sizeD=[]
    for j in range(3):
        r=R[:,:,j]
        s,u,v,f,a,b=Y[:,:,:,j].transpose(2,0,1,3)
        e1=err(r,s,u)+(2.e-16*norm(X)*norm(s) if j==2 else 0)
        e2=err(u,u[:,:,::-1].conj(),np.ones((1,1,1)))
        e3=err(s,s,v)
        e4=err(u,v,f)
        e5=err(v,s,a)
        W,ew=prod(u,u,precise=False)
        B,eb=prod(W,a,b,precise=False)
        e6=norm(B)+eb+ew*norm(a)
        S,U,V,A=map(norm,(s,u,v,a))
        eta=e2+e1*(2*U+e1)
        check(eta<1.e-4 and s[0,0,M].real>norm(s[0,1:,M])+norm(s[1:,:,M]),'unit norm / sign')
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
        print(j,'defects',' '.join('%.2g'%v for v in (e1,e2,e3,e4,e5,e6)), 'errF %.3g'%df,'S U %.2f %.2f'%(S,U))
    G=residual(X,F)
    G[:,:,0,[M-2,M+2]]=G[:,:,0,[M-2,M+2]].real
    G[:,:,1,M]=G[:,:,1,M].real
    roundoff=4.e-15*(norm(X*(abs(np.arange(-M,M+1))+abs(w0)+dw)**2)+4*norm(F))
    res=norm(G)+roundoff+3*sum(epsF)
    print('raw',norm(G),'roundoff',roundoff,'res',res,'Hess',max(Hess),'D',max(sizeD),'epsD',max(epsD))
    return res,5*max(epsD),5*max(Hess),5*max(sizeD),min(mins)

def tube(X,Y,A,K,M):
    check(2*K<=M<=500 and 10<=K<=180,'dimensions')
    check(A.shape[1:]==(8*K+1,8*K+1) and np.isfinite(A).all(),'inverse shape')
    check(np.all(X[:,:,0,[M-2,M+2]].imag==0) and np.all(Y[:,:,0]==Y[:,:,0,:,::-1].conj()),'input')
    check(norm(X)<20 and norm(Y)<500,'finite')
    r,e,H,D,mn=estimates2(X,Y)
    ends=[inverse(X[0],Y[0]+s*Y[1],A,3,w0+s*dw,0.) for s in [-1,1]]
    R,zl,zh,zm=np.max(ends,axis=0)
    da=dw**2+5*(.5*norm(Y[2:,:,4])+1.5*norm(Y[2:,:,5]))+1e-11
    print("R,zl,zh,zm,da",R,zl,zh,zm,da)
    R*=1.001
    zm+=R*(3*norm(Y[2:,:,3])+1e-11)
    tail=1.001/(K+1-abs(w0)-dw)**2
    b=D*tail*1.001
    zl=1.001*(zl+R*(da+e))+1e-12
    zh=1.001*(zh+R*(da+e))+1e-12
    den=.999*((1-zl)*(1-b)-zh*b)
    check(den>.02 and zl<.99 and b<.99,'comparison determinant')
    Q=1.001*max(R,tail*(1+zh))/den
    fh=3*norm(Y[:,:,3,:,[*range(M-K),*range(M+K+1,2*M+1)]])
    amp=1.002*((zm+tail*(1+zh)*fh)/den+Q*r)
    L=1.002*Q*H*(1+delta)
    Z=1.002*delta*Q*D
    Y0=1.002*(Q*r+delta*amp)
    rad=2*Y0
    score=2*Z+L*rad
    out=dict(K=K,M=M,det=den,Q=Q,res=r,e=e,H=H,D=D,amp=amp,rad=rad,score=score,uniq=min(1.99e-6,.98*(1-Z)/L),sep=mn*.999-1.e-5)
    print(' '.join('%s=%.5g'%(k,v) for k,v in out.items()))
    return out

def face(X,Y,A,r,t):
    K=r['K']; M=r['M']; ix=free(K,3)
    j=3*(2*K+1)+K
    def at(B):
        return np.sum(B*(t**np.arange(len(B))).reshape((-1,)+(1,)*(B.ndim-1)),axis=0)
    a,b=at(Y[0,:,4:])
    L=np.zeros(4*(2*K+1))
    L[j]=1
    D=matrix(-.5*a,-1.5*b,K,K,w0)
    L[ix]=-D[j,ix]@at(A)
    l=max(abs(L))
    check(1<=l<10,'row norm')
    av=np.pad(a,((0,0),(K*2,K*2)))
    bv=np.pad(b,((0,0),(K*2,K*2)))
    T=matrix(-.5*av,-1.5*bv,K,K+M,w0)
    H=free(K+M,3)
    e=max(abs((L@T)[H]))
    de=0.
    m0=2*(K+M)+1
    for i in range(1,len(X)):
        a,b=at(Y[i,:,4:])
        av=np.pad(a,((0,0),(K*2,K*2)))
        bv=np.pad(b,((0,0),(K*2,K*2)))
        T=matrix(-.5*av,-1.5*bv,K,K+M,0.,diag=False)
        if i<=2:
            J=np.arange(4*(2*K+1))
            data=2*dw*((J%(2*K+1))-K+w0) if i==1 else dw**2
            T[J,(J//(2*K+1))*m0+M+J%(2*K+1)]+=data
        de+=max(abs((L@T)[H]))
    e=1.01*(e+l*(2.e-10*((K+.6)**2+10*norm(Y[:,:,4:]))+r['e']+de))
    f=np.array([at(g[:,1,M]).imag for g in residual(X,Y[:,:,3])])
    rho=r['rad']
    dm=delta*(3*norm(Y[:,:,3])+r['D']*rho)
    err=1.01*(l*(r['res']+dm+.501*r['H']*rho**2)+e*rho+1e-11)
    print('face',t,'center',f[0],'swing',norm(f[1:]),'err',err,'l,e',l,e,'gap',abs(f[0])-norm(f[1:])-err)
    return [f[0],norm(f[1:]),err,l,e]
def separate(X):
    M=X.shape[-1]//2
    # Uniform coefficient balls over small Chebyshev subintervals.
    a=X[0,:,:,M]
    v=np.arange(len(a))
    w=norm(X[1:,:,:,M])+6e-5
    rr=norm(a*v[:,None]**2)/256+w
    x,y=(chebvander(np.arange(-256,257)/256,len(a)-1)@a).T
    D=abs(x)-abs(y)
    J=(x*y.conjugate()).imag
    return [min(D)-rr,max(D)+rr,min(J-rr*(np.maximum(abs(x),abs(y))+rr))]

def cell(a,b,key):
    t0,h=(a+b)/128,(b-a)/128
    K,M,p,d,q=95,295,14,8,4
    X,Y,A=tensor(t0,h,K,M,p,d,q)
    print('cell',a,b,K,M)
    expected=np.zeros((q+1,p+1))
    expected[0,:2]=[t0,h]
    check(np.all(X[:,:,1,M].imag==expected),'prescribed coefficient')
    r=tube(X,Y,A,K,M)
    check(r['rad']<r['uniq'] and r['score']<.9 and r['sep']>.28,'conditional solution')
    Dlo,Dhi,Jlo=separate(X)
    sep=separation(X.reshape(-1,2,2*M+1),2)
    print('Dlo Dhi Jlo trans consecutive',Dlo,Dhi,Jlo,*sep[:2])
    check(sep[0]>.84 and sep[1]>.14 and Jlo>.006,'phase and orientation')
    check((key=='P' and Dlo>.030) or (key=='S' and max(abs(Dlo),abs(Dhi))<.019),'separation')
    r.update(left=a,right=b,Dlo=Dlo,Dhi=Dhi,Jlo=Jlo,trans=sep[0],consecutive=sep[1])
    left=(X*((-1.)**np.arange(p+1))[None,:,None,None]).sum(axis=1)
    right=X.sum(axis=1)
    if a in (-13,-16):
        k,word,cyclic=polygon(right[0])
        print(key,'anchor',k,word,cyclic)
        check((k,cyclic)==(-2,'aaaa'),'braid')
        r['anchor']=[int(k),word,cyclic]
    for t in [-1,1]:
        if (t==-1 and a not in (-13,-16)) or (t==1 and b not in (-2,-14)):continue
        f=face(X,Y,A,r,t)
        sign=t if key=='P' else -t
        check(sign*f[0]-f[1]-f[2]>1.e-9,'strict sign')
        r['left_sign' if t==-1 else 'right_sign']=f
    return r,left,right

def certify(key):
    check(key in ('P','S'),'key')
    nodes=[-13,-10,-7,-5,-2] if key=='P' else [-16,-14]
    rows=[]
    for a,b in zip(nodes,nodes[1:]):
        r,left,right=cell(a,b,key)
        if rows:
            gap=norm(prev-left)+1e-11
            old=rows[-1]
            ratio=min((gap+old['rad'])/r['uniq'],(gap+r['rad'])/old['uniq'])
            print('join',a,gap,ratio)
            check(ratio<.95,'overlap')
            r.update(gap=gap,ratio=ratio)
        rows.append(r)
        prev=right
    Path('run-'+key+'.json').write_text(json.dumps(rows,indent=2,default=float,allow_nan=False)+'\n')
    print(key,'VERIFIED',len(rows),'cells')
if __name__=="__main__":
    np.seterr(over='raise',invalid='raise',divide='raise',under='ignore')
    for key in sys.argv[1:] or 'PS':
        certify(key)
