"""Run with Python 3 and NumPy. No other dependencies or input files."""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import sys,json,time
from pathlib import Path
import numpy as np
from bounds import verify, check, norm
from predict import make
from topology import polygon,separation,joined

# Frequency intervals in units of 1/256 turn. Then K,M,p,d.
PATCHES={
'E':[(0,16,38,100,12,8),(16,32,44,124,12,8),
     (32,48,52,152,12,8),(48,64,58,185,12,8),
     (64,80,76,230,14,9),(80,96,94,312,15,9),
     (96,104,106,362,13,9),(104,112,120,438,14,10),
     (112,120,148,492,14,10),(120,128,168,500,13,9)],
'I':[(-16,-8,88,250,12,7),(-8,0,86,240,12,7),(0,8,82,220,12,7),
     (8,16,80,222,13,8),(16,20,80,222,12,8),(20,28,84,256,17,9),
     (28,30,84,252,14,9),(30,31,84,252,14,9),(31,32,84,268,16,10)],
'C':[(-64,-60,118,374,14,8),(-60,-56,110,336,13,8),
     (-56,-48,104,328,14,9),(-48,-32,102,304,16,9),
     (-32,-16,92,266,14,8),(-16,0,82,235,14,8),
     (0,16,78,214,14,8),(16,32,78,214,17,9),
     (32,36,82,232,13,8),(36,40,82,246,15,9),(40,44,82,254,15,9)]}
RANGE={'E':(0,128),'I':(-16,32),'C':(-64,44)}
WORDS={'E':(0,'AbaB'),'I':(-2,'aaaa'),'C':(-2,'aaaa')}
def case(key,raw):
    a,b,K,M,p,d=raw
    dat=make(key,(a+b)/512,(b-a)/512,K,M,p,d)
    X,Y,A,g,t,h=dat
    check(g==dict(E=1,I=2,C=0)[key],"gauge")
    result=verify(*dat,verbose=False,delta=2**-35)
    sep=separation(X,g)
    L=np.sum(X*((-1.)**np.arange(len(X)))[:,None,None],axis=0)
    R=np.sum(X,axis=0)
    result.update(left=a,right=b,checkpoints=sep.tolist())
    print(key,a,b,' '.join('%s=%.5g'%(k,v) for k,v in result.items() if k!='checkpoints'),sep,flush=True)
    check(result['score']<.96 and result['rad']<result['uniq'] and result['sep']>.18,'uniform existence')
    if key=='I':check(sep[2]>.01,'orientation')
    if key=='C':check(sep[-1]>.05,'amplitude')
    if a==0:
        k,word,cyclic=polygon(L)
        print(key,'anchor',k,word,cyclic,flush=True)
        check((k,cyclic)==WORDS[key],'braid')
        result.update(anchor=[int(k),word,cyclic])
    return result,L,R

def certify(key):
    np.seterr(over='raise',invalid='raise',divide='raise',under='ignore')
    start=time.time()
    out=[]
    prev=None
    for row in PATCHES[key]:
        res,L,R=case(key,row)
        if prev is None:
            check(res['left']==RANGE[key][0],'start')
        else:
            last=out[-1]
            check(last['right']==res['left'],'gap')
            gap=joined(prev,L)
            ratio=min((gap+last['rad'])/res['uniq'],(gap+res['rad'])/last['uniq'])
            check(ratio<.99,'overlap')
            res.update(gap=gap,ratio=ratio)
        prev=R
        out.append(res)
    check(out[-1]['right']==RANGE[key][1] and any('anchor' in r for r in out),'end')
    print(key,'PASS',len(out),'intervals, seconds',int(time.time()-start),flush=True)
    return out

if __name__=='__main__':
    args=sys.argv[1:]
    if args and args[0]=='patch':
        key=args[1]
        for j in args[2:]:case(key,PATCHES[key][int(j)])
    else:
        for key in args or 'EIC':
            out=certify(key)
            Path('run-'+key+'.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=float)+'\n')
        print('VERIFIED',' '.join(args or 'EIC'))
