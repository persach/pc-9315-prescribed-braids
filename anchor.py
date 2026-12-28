"""Optional PC-14356 comparison. See README for the pinned supplementary input."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from syzygies import (SEED,N,S,I,decimal,step,jet,padded,area,delta,check,
                      count,compare,Q_PAD,V_PAD)

PAIRS_123 = ((0,1),(0,2),(1,2))
def winds(slabs,i,j):
    # Signed count on the positive real ray. Track each cluster meeting y=0.
    prev=delta(slabs[0],i,j)[1].sign()
    check(prev and prev==delta(slabs[-1],i,j)[1].sign(),'ray endpoints')
    event=None
    total=0
    for box in slabs:
        x,y=delta(box,i,j)
        if y.sign()==0:
            s=delta(box[6:],i,j)[1].sign()
            now=x.sign(),s
            check(all(now) and event in (None,now),'ray ambiguous')
            event=now
        elif event:
            check(y.sign()==-prev and y.sign()==event[1],'ray direction')
            if event[0]>0: total+=event[1]
            event=None; prev=y.sign()
        else:check(y.sign()==prev,'untracked transition')
    check(event is None,'last cluster')
    return total

name,T,*data=SEED.split()
check(name=='45' and len(data)==12 and N==1000,'seed or mesh')
check(Q_PAD==S//5000 and V_PAD==S//500,'stated comparison radii')
z=z0=list(map(decimal,data))
h=decimal(T).scale(1,N)
check(h.lo==h.hi,'step')
# Control the short mismatch in periods using the state and time errors
# from PC-14356, section 7. The near-start box must miss all four cuts.
tiny=[x.pad(S//10**6) for x in z0]
check(max(x.mag() for x in jet(tiny,I(S),1)[1])<20*S,'local field')
check(area(tiny).sign()==-1 and
      all(delta(tiny,i,j)[1].sign() for i,j in PAIRS_123),'period overhang')

# On each step the segment joining the decimal and exact states must
# stay in the box used to bound the acceleration derivative.
wide_slabs=[]
for _ in range(N):
    z,B,_=step(z,h)
    wide_slabs.append(padded(B))
check(max((x-y).mag() for x,y in zip(z,z0))<S//10**12,'decimal closure')
print('Expanded comparison: 500 steps from each end, q padding 0.0002, v padding 0.002')
compare(wide_slabs[:N//2],h,'Forward')
compare(wide_slabs[N//2:][::-1],h,'Backward')

# Endpoint enclosures help classify crossings. They are not time steps.
wide=[padded(z0),*wide_slabs,padded(z)]
check(area(wide[0]).sign()==-1 and count(wide)=='23'*4,'syzygies')
w=[winds(wide,i,j) for i,j in PAIRS_123]
check(w==[-2,-2,2],'pair windings')
print('BHH:45 padded tubes: syzygies',count(wide),'first crossing up, winding',w)
print('Chart x = q2-q1, w = (q3-q1)/x. Braid z^-2 a^4.')
