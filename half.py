"""One imported symmetric half-flight at theta=-36*pi/115. See BRIDGE.md."""
import sys
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from syzygies import I, S, ZERO, step, check, dot, delta, PAIRS, decimal

def atan(q):
    return sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(40)),F(0))
pi=16*atan(5)-4*atan(239)
u=16*(F(15,16)-36*pi/115)
check(abs(u)<F(9,10),'chart parameter')
poly=Path(sys.argv[2])/'out'/'SI-32--28.poly'
X=[]
for row in poly.read_text().splitlines()[:4]:
    c=[F(float.fromhex(v)) for v in row.split()]
    check(len(c)==30 and sum(map(abs,c))<20,'predictor')
    p=sum(b*u**(i//2) for i,b in enumerate(c))
    X.append(I(round(p*S)))
U,v,w,H=X
check(U.hi<decimal('1.75').lo and H.hi<8*S,'seed')
z=[U.scale(-2,3),ZERO,U.scale(1,3),I(S),U.scale(1,3),I(-S),
   ZERO,v,w,v.scale(-1,2),w.scale(-1),v.scale(-1,2)]
N=2048
h=H.scale(1,N)
e=decimal('1.2e-13')
r=e; vel=e
pad=S//1000
for j in range(N):
    z,B,_=step(z,h)
    B=[x.pad(pad) for x in B]
    d2=I(min(dot(delta(B,i,k),delta(B,i,k)).lo for i,k in PAIRS))
    K=(d2*d2.sqrt()).inv().scale(6)
    r=(r+h*vel)*(I(S)-h*h*K).inv()
    vel=vel+h*K*r
    check(r.hi<pad,'position comparison')
check(max(x.mag() for x in z[6:])+vel.hi<3*S,'endpoint speed')
# Cover the time discrepancy by a first-exit box at the endpoint.
B=[x.pad(S//100 if j<6 else 2*S) for j,x in enumerate(z)]
from syzygies import jet
check(max(x.mag() for x in jet(B,I(S),1)[1])<100*S,'overhang')
z=[x.pad(pad+S//10**10) for x in z]
rH=[(z[k+2]+z[k+4]).scale(1,2)-z[k] for k in range(2)]
lo=dot(rH,rH).sqrt().lo
check(lo>decimal('2.04').hi,'half-period separation')
print('incoming |r| < 1.75, outgoing |r| > 2.04')
print('pre-overhang errors x 10^9, position and velocity',*[-(-x.hi*10**9//S) for x in (r,vel)])
