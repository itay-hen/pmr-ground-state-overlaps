import sys,numpy as np
def load(fs,cols=(0,1)):
    out=[]
    for f in fs:
        L=open(f).read().split('\n'); le=float(L[-2][1:]); a=np.loadtxt(L[:-2]); out.append((le,a))
    return out
def est(runs,i,j,nb=20):
    # jackknife over all blocks of all runs; bias removed run by run
    n=[];d=[]
    for le,a in runs:
        k=len(a)//nb*nb; n+=list(a[:k,i].reshape(nb,-1).mean(1)*np.exp(-le)); d+=list(a[:k,j].reshape(nb,-1).mean(1))
    n=np.array(n);d=np.array(d);N=len(n);f=-np.log(n.sum()/d.sum());J=-np.log((n.sum()-n)/(d.sum()-d));return f,np.sqrt((N-1)/N*((J-J.mean())**2).sum())
if __name__=='__main__':
    for f in sys.argv[1:]:
        r=load([f]);print(f,'uniform %.4f(%.4f)  projected %.4f(%.4f)'%(est(r,0,1)+est(r,2,3)))
