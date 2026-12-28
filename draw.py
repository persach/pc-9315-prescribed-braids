"""Draw the two disjoint conditional intervals as a vector chart."""
from pathlib import Path
import numpy as np
def draw():
    x=np.loadtxt('crossing-curves.csv',skiprows=1,delimiter=',')
    v=260
    assert np.max(abs(x[:,2]))<v
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="544" viewBox="0 0 1120 544" role="img" aria-labelledby="t d">',
         '<title id="t">Two crossings at fixed rotation</title>',
         '<desc id="d">Finite Fourier estimates for the omitted scalar in the S and P parameter intervals. Each curve crosses zero in each interval. The article proves endpoint signs on a continuum.</desc>',
         '<rect width="1120" height="544" fill="white"/>',
         '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#192d46">']
    def label(a,b,s,size=15,weight=400,anchor='start',color='#192d46'):
        svg.append(f'<text x="{a}" y="{b}" font-weight="{weight}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{s}</text>')
    def line(a,b,c,d,stroke='#e1e6eb',width=1,dash=''):
        svg.append(f'<path d="M{a},{b} L{c},{d}" stroke="{stroke}" stroke-width="{width}" fill="none" stroke-dasharray="{dash or "none"}"/>')
    label(28,38,'The omitted equation changes sign twice',24,650)
    label(28,66,'Residual in units of 10⁻⁹',16,400,color='#526478')
    colors=['#1b59a1','#9d3c16','#007460']
    patterns=['8 4','','2 4']
    for i,name in enumerate(['Lower limit','Center','Upper limit']):
        a=592+164*i
        line(a,49,a+32,49,colors[i],3,patterns[i])
        label(a+41,54,name,15)
    for left,right,a,b,xs,key in [(-16,-14,82,382,[-16,-15.5,-15,-14.5,-14],'S'),(-13,-2,434,1084,range(-13,-1),'P')]:
        fx=lambda r: a+(r-left)*(b-a)/(right-left)
        fy=lambda r: 282-160*r/v
        label(a,103,'Interval '+key,17,650)
        for t in xs:
            line(fx(t),122,fx(t),442,'#e6ebef')
            label(fx(t),463,('%g'%t).replace('-','−'),14,400,'middle')
        for t in (-200,-100,0,100,200):
            line(a,fy(t),b,fy(t),'#6b7884' if t==0 else '#d8e1e7',1.6 if t==0 else 1)
            if key=='S':label(a-10,fy(t)+5,str(t).replace('-','−'),14,400,'end')
        for i in [0,2,1]:
            z=x[(x[:,0]==i-1)&(x[:,1]>=left)&(x[:,1]<=right)]
            pts=' '.join('%.2f,%.2f'%(fx(r),fy(s)) for _,r,s in z)
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{colors[i]}" stroke-width="2.8" stroke-linejoin="round" stroke-linecap="round" stroke-dasharray="{patterns[i] or "none"}"/>')
            for _,r,s in z[[0,-1]]:
                svg.append(f'<circle cx="{fx(r)}" cy="{fy(s)}" r="3.8" fill="{colors[i]}"/>')
    label(582,496,'Prescribed coefficient 64 Im y₀',16,500,'middle')
    label(28,529,'Equal masses. Curves illustrate finite Fourier estimates at three rotation rates. The proof bounds all rates between the limits.',14,400,color='#526478')
    svg.append('</g></svg>')
    Path('crossings.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
if __name__=="__main__":draw()
