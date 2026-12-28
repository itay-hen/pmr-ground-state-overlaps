"""Finite-length fidelity ln F_beta of an open chain with its central bond severed, from Eqs. (gaussian) and (flow) of the free-fermion appendix."""
import numpy as np
from scipy.linalg import expm
def A(N,G,cut):
    a=np.zeros((2*N,2*N))
    for j in range(N-1):
        if cut and j==N//2-1: continue
        # J ZZ = -i J b_j a_{j+1};  -G XX = -i G a_j b_{j+1}; H=(i/4) g^T A g
        for p,q,c in ((2*j+1,2*j+2,-1.),(2*j,2*j+3,-G)): a[p,q]+=2*c; a[q,p]-=2*c
    return a
def evolve(N,G,cut,t,par,steps):
    a=A(N,G,cut); M=np.zeros((2*N,2*N))
    # XX=1 on each bond: i a_j b_{j+1}=1  =>  M[a_j,b_{j+1}]=1; parity fixes the pair (b_1,a_N)
    for j in range(N-1): M[2*j,2*j+3]=1; M[2*j+3,2*j]=-1
    M[1,2*N-2]=par; M[2*N-2,1]=-par
    e=lambda M:-.5*np.sum(a*M); f=lambda M:-(a+M@a@M); h=t/steps; ln=0.
    for _ in range(steps):
        k1=f(M);M2=M+h/2*k1;k2=f(M2);M3=M+h/2*k2;k3=f(M3);M4=M+h*k3;k4=f(M4)
        ln+=h/6*(e(M)+2*e(M2)+2*e(M3)+e(M4)); M=M+h/6*(k1+2*k2+2*k3+k4)
    return M,ln
def lnF(N,G,beta,steps):
    L=[]; s=[]
    for par in (1,-1):
        (Mu,a),(Mv,b)=(evolve(N,G,c,beta/2,par,steps) for c in (0,1))
        L.append((a+b)/2+.25*np.linalg.slogdet((Mu+Mv)/2)[1]); s.append((a,b))
    lse=np.logaddexp.reduce; s=np.array(s)
    return 2*(lse(L)-np.log(2))-(lse(s[:,0])-np.log(2))-(lse(s[:,1])-np.log(2))
if __name__=='__main__':
    for N,b in ((8,8),(32,8),(64,16)): print(N,b,[round(float(lnF(N,.5,b,n)),7) for n in (400,800)])
