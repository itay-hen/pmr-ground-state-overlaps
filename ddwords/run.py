"""Run the paired-word sampler with both joins and three spin starts."""
import argparse
import concurrent.futures
import hashlib
import json
import platform
from pathlib import Path
import subprocess

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('plan',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    exe=a.exe.resolve()
    plan=json.loads(a.plan.read_text())
    jobs=[]
    seen=set()
    for name,(w,h,b,g,mode,burn,n,runs,seed) in plan.items():
        if not name.isidentifier() or runs<6 or runs%6 or n<512 or n%512:
            raise ValueError('need sets of six starts and complete 512-record batches')
        for i in range(runs):
            s=seed+103*i
            if s in seen:
                raise ValueError('duplicate seed')
            seen.add(s)
            jobs.append((name,[w,h,b,b,g,mode,burn,n,i%6,s]))
    a.out.mkdir()
    (a.out/'manifest.json').write_text(json.dumps(dict(plan=plan,jobs=jobs,
        executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
        workers=a.workers,system=platform.platform()),indent=2))
    def run(job):
        name,params=job
        (a.out/name).mkdir(exist_ok=True)
        f=a.out/name/str(params[-1])
        with f.with_suffix('.partial').open('x') as o, f.with_suffix('.log').open('x') as l:
            subprocess.run([str(exe),*map(str,params)],stdout=o,stderr=l,check=True)
        f.with_suffix('.partial').rename(f.with_suffix('.csv'))
        print(name,params[-1],flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:
        list(pool.map(run,jobs))

if __name__=='__main__':
    main()
