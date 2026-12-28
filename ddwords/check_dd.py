"""Compare fast DD values to independent 80-digit power series."""
import argparse
import math
from pathlib import Path
import random
import subprocess
import mpmath as mp


def reference(hist,t,lam):
    a=mp.mpf(min(hist))
    q=sum(hist.values())-1
    s=mp.mpf(lam)-a
    nodes=[(mp.mpf(x)-a,m) for x,m in hist.items()]
    if len(nodes)==1:
        log_d=a*t+q*mp.log(t)-mp.loggamma(q+1)
    elif len(nodes)==2:
        v,m=max(nodes)
        log_d=a*t+q*mp.log(t)-mp.loggamma(q+1)+mp.log(mp.hyp1f1(m,q+1,t*v,maxterms=500000))
    else:
        powers=[mp.mpf(0)]
        hh=[mp.mpf(1)]
        term=mp.mpf(t)**q/math.factorial(q)
        total=term
        for k in range(1,10000):
            powers.append(sum(c*x**k for x,c in nodes))
            hh.append(mp.fdot(hh,powers[:0:-1])/k)
            term*=mp.mpf(t)/(q+k)
            total+=term*hh[-1]
            if term*hh[-1]<mp.mpf('1e-45')*total:
                break
        else:
            raise ArithmeticError('reference series failed to converge')
        log_d=a*t+mp.log(total)
    log_b=log_d+sum(c*mp.log(s-x) for x,c in nodes)-t*mp.mpf(lam)
    return float(log_d),float(log_b)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ddcheck',type=Path)
    args=parser.parse_args()
    mp.mp.dps=80
    rng=random.Random(31741)
    cases=[(4,{0:1}),(4,{7600:1}),(4,{7540:2800}),
           (4,{7300:1300,7550:1400}),(4,{0:1,7400:1}),
           (4,{0:10000,20000:3000}),(4,{10000:20000,50000:1}),
           (8,{0:1,4:1,30:2}),(4,{7500:500,7510:300,7514:1100,7544:800}),
           (4,{0:1,2:1,10:1,48:1})]
    for _ in range(48):
        shift=rng.randint(0,30000)
        cases.append((rng.choice([.125,.5,1,2]),
                      {shift+rng.randrange(25):rng.randrange(1,40) for i in range(8)}))
    data=''.join(f"{t} {len(hist)} "+' '.join(f"{i} {n}" for i,n in hist.items())+'\n'
                 for t,hist in cases)
    out=subprocess.check_output([args.ddcheck.resolve()],input=data,text=True)
    err=[]
    for (t,hist),row in zip(cases,out.splitlines(),strict=True):
        d,lam,s=map(float,row.split())
        a,b=reference(hist,t,lam)
        err.append((abs(d-a),abs(s-b)))
        if not (abs(s-b)<1e-9 and abs(d-a)<1e-8):
            raise AssertionError((t,hist,d,lam,s,a,b))
    print(len(cases),'worst log D and scaled log errors',max(x for x,y in err),max(y for x,y in err))


if __name__=='__main__':
    main()
