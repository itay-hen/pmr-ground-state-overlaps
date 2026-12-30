"""Exact overlaps at Gamma=J in the basis with diagonal charge, H=-sum(XX+YY), for the uniform and the zero-charge trial states."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
def run(w,h,cut,beta):
    N=w*h; pc=lambda s:(s//h>=w//2)*1+(2*(s%h>=h//2) if cut=='q' else 0)
    B=[(s,s+h) for s in range(N-h)]+[(s,s+1) for s in range(N) if s%h<h-1]; z=np.arange(1<<N)
    def H(bs):
        M=csr_matrix((1<<N,1<<N))
        for i,j in bs:
            k=((z>>i)^(z>>j))&1==1; M=M+csr_matrix((np.full(k.sum(),2.),(z[k]^(1<<i)^(1<<j),z[k])),shape=(1<<N,)*2)
        return M
    HA,HB=H(B),H([b for b in B if pc(b[0])==pc(b[1])]); m=lambda S:sum(2*((z>>i)&1)-1 for i in S)
    tot=m(range(N))==0; loc=np.ones(1<<N,bool)
    for p in {pc(s) for s in range(N)}: loc&=m([s for s in range(N) if pc(s)==p])==0
    o=[]
    for a,b in((tot,loc),(np.ones(1<<N,bool),)*2):
        A=expm_multiply(HA*beta/2,a.astype(float));C=expm_multiply(HB*beta/2,b.astype(float)); o.append(-np.log((A@C)**2/((A@A)*(C@C))))
    return o
if __name__=='__main__':
    import os,subprocess,sys
    from estimate import load,est; from concurrent.futures import ThreadPoolExecutor as P
    X='./overlap_symmetric'; os.makedirs('out',exist_ok=True); J=[(4,2,'v',2),(4,2,'q',2),(4,4,'v',2),(4,4,'q',2),(4,4,'q',4)]
    def sim(j,s):
        w,h,c,b=j; f=f'out/ex_{w}{h}{c}{b}_{s}.txt'; subprocess.run([X,str(w),str(h),str(b),c,'2000','40000',str(s),'4'],stdout=open(f,'w'),stderr=subprocess.DEVNULL); return f
    with P(4) as e: F={j:list(e.map(lambda s:sim(j,s),range(501,505))) for j in J}
    for j in J:
        r=load(F[j]);x=run(*j);p=est(r,2,3);u=est(r,0,1);print(j,'zero charge %.4f(%.4f) exact %.4f [%.1f]  uniform %.4f(%.4f) exact %.4f [%.1f]'%(*p,x[0],(p[0]-x[0])/p[1],*u,x[1],(u[0]-x[1])/u[1]),flush=True)
