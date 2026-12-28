"""Illustration only. Recompute the signed conditional residual by finite Fourier truncation."""
from bifurcation import np, w0, dw, guess, corrected, parts, flat, Path
from numpy.polynomial.chebyshev import chebfit,chebval
import csv

def samples():
    K=95
    for u in (-1,0,1):
        w=w0+u*dw
        c=guess(K)
        for t in np.linspace(c[1,K].imag,-16/64,26)[1:]:
            c=corrected(c,t,w)
        for left,right in [(-16,-14),(-13,-10),(-10,-7),(-7,-5),(-5,-2)]:
            v=-np.cos(np.arange(11)*np.pi/10)
            r=[]
            for t in (left+right+(right-left)*v)/128:
                c=corrected(c,t,w)
                F,_=parts(c,w)
                r.append(F[3*(2*K+1)+K]*1e9)
            co=chebfit(v,r,10)
            print(u,left,right,r[0],r[-1])
            for t in np.linspace(-1,1,81):
                yield u,(left+right+(right-left)*t)/2,chebval(t,co)
if __name__=="__main__":
    with open("crossing-curves.csv","w",newline="",encoding="utf-8") as f:
        writer=csv.writer(f)
        writer.writerow(['u','64 Im y0','residual in units 1e-9'])
        writer.writerows(samples())
    from draw import draw
    draw()
