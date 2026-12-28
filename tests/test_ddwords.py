"""Operator-word checks against independent unshifted dense propagation."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from scipy.linalg import expm_frechet
from scipy.special import logit

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ddwords.analyze import analyze


def exact(w,h,beta,gamma,mode):
    """F and mean permutation order per side from d log Z / d log Gamma."""
    n=w*h
    basis=np.arange(1<<n)
    trial=np.ones(1<<n)
    def leg(cut):
        v=np.zeros((basis.size,basis.size))
        hops=np.zeros_like(v)
        for i in range(n):
            for di,deleted in ((1,i%w+1==w//2),(w,mode=='quadrants' and i//w+1==h//2)):
                j=i+di
                if j>=n or (di==1 and j%w==0) or (cut and deleted):
                    continue
                v[basis,basis]+=1-2*(((basis>>i)^(basis>>j))&1)
                hops[basis,basis^(1<<i)^(1<<j)]+=1
        prop,deriv=expm_frechet(-.5*beta*(v-gamma*hops),.5*beta*gamma*hops)
        return prop@trial,deriv@trial
    a,da=leg(False)
    b,db=leg(True)
    straight=(a@a)*(b@b)
    cross=(a@b)**2
    ds=2*((a@da)*(b@b)+(b@db)*(a@a))
    dx=2*(a@b)*(da@b+a@db)
    odds=8 if mode=='quadrants' else 2
    return np.log(cross/straight),.5*(ds+odds*dx)/(straight+odds*cross)


class TestWords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.folder=Path(cls.tmp.name)
        cls.exe=cls.folder/'sample'
        for src,exe in [('ddwords/main.cpp',cls.exe),('tests/ddword_test.cpp',cls.folder/'invariants'),
                        ('tests/ddword_balance.cpp',cls.folder/'balance')]:
            subprocess.run(['c++','-O3','-std=c++20',str(ROOT/src),'-o',str(exe)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_marked_ratios(self):
        subprocess.run([str(self.folder/'invariants')],check=True)

    def test_exhaustive_balance(self):
        subprocess.run([str(self.folder/'balance')],check=True)

    def test_dense(self):
        for w,h,b,g,mode in [(2,1,1.,.5,'vertical'),(2,2,2.,.8,'quadrants'),
                             (2,3,.5,.4,'vertical'),(3,2,1.25,1.,'quadrants'),
                             (4,2,2.,.8,'quadrants')]:
            exact_f,exact_q=exact(w,h,b,g,mode)
            cmd=[str(self.exe),*map(str,[w,h,b,b,g,mode,1024,65536,5,919871])]
            stdout=subprocess.run(cmd,text=True,capture_output=True,check=True).stdout
            j,l,r=np.loadtxt(stdout.splitlines()[1:],delimiter=',',usecols=(0,4,5)).T
            value=logit(j.mean())-np.log(8 if mode=='quadrants' else 2)
            order=(l+r).mean()/2
            print('dense',w,h,mode,'logF observed/exact',value,exact_f,'q',order,exact_q)
            self.assertLess(abs(value-exact_f),.075)
            self.assertLess(abs(order-exact_q),.055*(1+exact_q))

    def test_runs(self):
        plan=self.folder/'case.json'
        base=self.folder/'case'
        spec=[3,2,1,.8,'quadrants',512,4096,6,6565331]
        plan.write_text(json.dumps(dict(example=spec)))
        subprocess.run([sys.executable,str(ROOT/'ddwords/run.py'),str(self.exe),
                        str(plan),str(base),'--workers','2'],stdout=subprocess.PIPE,check=True)
        summary=self.folder/'summary.json'
        subprocess.run([sys.executable,str(ROOT/'ddwords/analyze.py'),
                        str(base),str(summary)],check=True)
        d=json.loads(summary.read_text())['example']
        self.assertLess(abs(d['logF']-exact(*spec[:5])[0]),.15)
        f=next((base/'example').glob('*.csv'))
        lines=f.read_text().splitlines()
        lines[1:3]=['1,1,1,1,1,1,1,1','0,0,0,0,1,1,1,1']
        f.write_text('\n'.join(lines)+'\n')
        with self.assertRaisesRegex(ValueError,'rejection'):
            analyze(base/'example',spec)

    def test_invalid(self):
        for b,g,mode in [(2,.8,'quadrants'),(1,1.1,'vertical'),(1,0,'vertical'),
                          (1,.8,'connected'),(1,'nan','vertical')]:
            args=[self.exe,'4','4','1',str(b),str(g),mode,'128','512','0','5162']
            self.assertNotEqual(subprocess.run(args,capture_output=True).returncode,0)


if __name__=='__main__':
    unittest.main()
