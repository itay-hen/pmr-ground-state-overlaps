"""Estimate ln F from actual post-Metropolis join counts on independent streams."""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.special import logit
from scipy.stats import f_oneway, norm, rankdata, t, ttest_ind


def rhat(x):
    """Largest rank-normalized split R-hat of the original and folded values."""
    m,n=x.shape
    halves=x.reshape(2*m,n//2)
    def statistic(values):
        ranks=rankdata(values,axis=None).reshape(values.shape)
        z=norm.ppf((ranks-.375)/(ranks.size+.25))
        within=z.var(axis=1,ddof=1).mean()
        if within==0:
            raise ValueError('constant split chains')
        return float(np.sqrt(1.-2/n+z.mean(axis=1).var(ddof=1)/within))
    return max(statistic(halves),statistic(abs(halves-np.median(halves))))


def inefficiency(x):
    # Same convention as the earlier overlap runs. Stop before the first
    # nonpositive consecutive pair starting with lags 1 and 2.
    f=np.fft.rfft(x-x.mean(),n=2*len(x))
    ac=np.fft.irfft(abs(f)**2)[:len(x)]
    if ac[0]<=0:
        raise ValueError('constant stream')
    pairs=(ac[1:-1:2]+ac[2::2])/ac[0]
    i=np.flatnonzero(pairs<=0)
    return float(1+2*pairs[:i[0] if i.size else len(pairs)].sum())


def load(path,n):
    with path.open() as stream:
        if stream.readline().strip()!='crossed,trial,accept,prob,q_l,q_r,n_l,n_r':
            raise ValueError('unexpected file '+str(path))
        a=np.loadtxt(stream,delimiter=',')
    if a.shape!=(n,8) or not np.isfinite(a).all():
        raise ValueError('missing or invalid records')
    j,tr,acc,p,l,r,nl,nr=a.T
    if (not np.isin(a[:,:3],[0,1]).all() or (p<0).any() or (p>1).any()
            or (a[:,4:]<0).any() or (a[:,4:]%1!=0).any()
            or (nl<l).any() or (nr<r).any() or ((j!=tr)&(acc==1)).any()):
        raise ValueError('invalid proposals')
    cols=a[:,[0,4,5]]
    if ((np.diff(cols,axis=0)!=0) & (acc[1:,None]==0)).any():
        raise ValueError('state changed on rejection')
    notes=path.with_suffix('.log').read_text().split()
    if notes[::2]!=['elapsed','first_accept']:
        raise ValueError('run log incomplete')
    return a,float(notes[1]),int(notes[3])


def analyze(folder,spec):
    w,h,b,gamma,mode,burn,n,k,base=spec
    seeds=[base+103*i for i in range(k)]
    if mode not in ('vertical','quadrants') or k%6 or n%512:
        raise ValueError('bad plan')
    if {int(p.stem) for p in folder.glob('*.csv')}!=set(seeds) or list(folder.glob('*.partial')):
        raise ValueError('incomplete directory')
    rows,times,first=zip(*(load(folder/f'{s}.csv',n) for s in seeds))
    if min(first)<0 or max(first)>=burn:
        raise ValueError('no accepted transition during warm-up')
    j,tr,acc,pr,l,r,nl,nr=np.moveaxis(np.stack(rows),2,0)
    changes=np.abs(np.diff(j,axis=1)).sum(axis=1)
    if not changes.min():
        raise ValueError('no join change')
    by=j.mean(axis=1)
    p=by.mean()
    offset=(3 if mode=='quadrants' else 1)*np.log(2.)
    e=by.std(ddof=1)/np.sqrt(k)
    ci=p+np.array([-1.,1.])*t.ppf(.975,k-1)*e
    if not 0<ci[0]<ci[1]<1:
        raise ValueError('need more independent samples')
    delta=j[:,n//2:].mean(axis=1)-j[:,:n//2].mean(axis=1)
    drift=delta.mean()+np.array([-1.,1.])*t.ppf(.975,k-1)*delta.std(ddof=1)/np.sqrt(k)
    batch=j.reshape(-1,512).mean(axis=1)
    rh={key:rhat(a) for key,a in [('join',j),('left',l),('right',r)]}
    groups=[by[i::3] for i in range(3)]
    joins=[by[np.arange(k)%6//3==i] for i in range(2)]
    gain=p*(1-p)
    gi=np.array([inefficiency(a) for a in j])
    return dict(spec=spec,logF=float(logit(p)-offset),se=float(e/gain),
                interval95=(logit(ci)-offset).tolist(),p=float(p),
                block_se=float(batch.std(ddof=1)/np.sqrt(batch.size)/gain),
                rhat=rh,inefficiency_max=float(gi.max()),ess=float((n/gi).sum()),
                switches_min=int(changes.min()),switch_rate=float(changes.mean()/(n-1)),
                acceptance=float(acc.mean()),mean_probability=float(pr.mean()),
                spin_p=float(f_oneway(*groups).pvalue),
                initial_join_p=float(ttest_ind(*joins,equal_var=False).pvalue),
                spin_logF=[float(logit(v.mean())-offset) for v in groups],
                initial_join_logF=[float(logit(v.mean())-offset) for v in joins],
                late_minus_early_ci95=drift.tolist(),
                mean_q=float((l+r).mean()/2),max_q=int(max(l.max(),r.max())),
                mean_augmented_size=float((nl+nr).mean()/2),
                median_seconds=float(np.median(times)),
                seeds=[dict(seed=s,start=i%6,elapsed=times[i],first_accept=first[i],
                            p=float(by[i]),changes=int(changes[i]),g=float(gi[i]))
                       for i,s in enumerate(seeds)])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('campaign',type=Path)
    p.add_argument('summary',type=Path)
    args=p.parse_args()
    manifest=json.loads((args.campaign/'manifest.json').read_text())
    results={}
    jobs=[]
    seen=set()
    for name,spec in manifest['plan'].items():
        w,h,b,g,mode,burn,n,k,seed=spec
        for i in range(k):
            s=seed+103*i
            if s in seen:
                raise ValueError('duplicate seed')
            seen.add(s)
            jobs.append([name,[w,h,b,b,g,mode,burn,n,i%6,s]])
        a=analyze(args.campaign/name,spec)
        results[name]=a
        print(f"{name:10} logF {a['logF']:.6f} ± {a['se']:.6f}  "
              f"accept {a['acceptance']:.3f}  min switches {a['switches_min']}  "
              f"max R {max(a['rhat'].values()):.5f}  max g {a['inefficiency_max']:.2f}")
    if manifest['jobs']!=jobs:
        raise ValueError('jobs or starts inconsistent with plan')
    with args.summary.open('x') as out:
        json.dump(results,out,indent=2,allow_nan=False)

if __name__=='__main__':
    main()
