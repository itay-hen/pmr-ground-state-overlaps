# vertex coefficient from the operators on the equator: kappa=(1/2pi) int dlam {lndet[(A+B)/2]-lndet A/2-lndet B/2}
import numpy as np, sys
from scipy.special import loggamma
def Nm(m,lam):  # Dirichlet-to-Neumann eigenvalue of a hemisphere, degree -1/2+i lam, order m
    return 2*np.exp(2*(loggamma((m+1.5+1j*lam)/2).real-loggamma((m+.5+1j*lam)/2).real))
def basis(kind,n,Phi):
    x=(np.arange(n)+.5)/n; j=np.arange(n)
    q={'NN':j,'DD':j+1,'DN':j+.5}[kind]; f=np.cos if kind=='NN' else np.sin
    V=f(np.pi*np.outer(x,q)); V/=np.linalg.norm(V,axis=0); h=Phi/n; return V,2/h*np.sin(q*np.pi/n/2)
def G(kind,n,Phi,lam):
    V,m=basis(kind,n,Phi);W,p=basis('NN',n,Phi);a=Nm(m,lam);b=Nm(p,lam)
    S=((V*a)@V.T+(W*b)@W.T)/2; return np.linalg.slogdet(S)[1]-.5*np.log(a).sum()-.5*np.log(b).sum()
def run(n):
    t,w=np.polynomial.legendre.leggauss(28); s=(t+1)*2.0; lam=np.sinh(s)*1.0; w=w*2.0*np.cosh(s)  # lam up to sinh 4=27
    out=[]
    for l in lam: out.append((G('DN',n,np.pi/2,l),G('DD',n,np.pi/2,l),G('DD',2*n,np.pi,l)))
    dn,dd,st=np.array(out).T; T=(dn-st/2); D=(dd-st)
    return (w@T)/np.pi,(w@D)/np.pi,T[-1],D[-1]
if __name__=='__main__':
    for n in (16,32,64,128,256): 
        a=run(n); print(n,'kT %.6f (1/32=.03125) kDD %.6f kX %.6f tails %.1e %.1e'%(a[0],a[1],2*a[0]+a[1],a[2],a[3]),flush=True)
