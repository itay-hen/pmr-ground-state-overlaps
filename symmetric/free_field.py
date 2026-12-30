import numpy as np
from vertex import run,basis
r={n:run(n)[:2] for n in(64,128,256,512)}
def rich(v): # powers 1/n,1/n^2,1/n^3
    n=np.array(sorted(r),float); return np.linalg.solve(np.c_[n**0,1/n,1/n**2,1/n**3],v)[0]
T=rich([r[n][0] for n in sorted(r)]);D=rich([r[n][1] for n in sorted(r)])
print('kT %.7f kDD %.7f kX %.7f  k_quad=%.6f'%(T,D,2*T+D,1.5+4*T+2*T+D))
# finite projection length tau=x*L (velocity 1), Dirichlet start, uniform mode flat
def ld(L,x):
    n=L//2;b={}
    for k in('NN','DN'): V,_=basis(k,n,1.);q=np.arange(n)+(0 if k=='NN' else .5);b[k]=(V,(2*np.sin(np.pi*q/n/2))**2)
    def op(kx,ky):
        V=np.kron(b[kx][0],b[ky][0]);e=np.sqrt(np.add.outer(b[kx][1],b[ky][1]).ravel())
        if x: e=np.where(e>1e-9,e/np.tanh(np.maximum(e,1e-9)*x*L),0)
        return (V*e)@V.T,e
    B,eb=op('NN','NN');lb=np.log(eb[eb>1e-9]).sum();o=[]
    for s in(('DN','NN'),('DN','DN')): A,ea=op(*s);o.append(np.linalg.slogdet(A+B)[1]-.5*np.log(ea).sum()-.5*lb-n*n*np.log(2)+np.log(L))
    return np.array([o[0],2*o[0]+o[1]])
Ls=np.array([16,20,24,32,40,48,64,80,96,112,128.]);
ref=None
for x in(0,.5,.25,.125):
    Y=np.array([ld(int(L),x) for L in Ls]);X=np.c_[Ls**0,Ls,np.log(Ls),1/Ls,1/Ls**2]
    p=np.linalg.lstsq(X,Y,rcond=None)[0]; ref=Y if ref is None else ref
    print('tau/L',x or 'inf','k halves %.5f quadrants %.5f'%tuple(p[2]),'shift of -lnF at 16, 128:',(Y-ref)[[0,-1]].round(4).tolist())
# shapes: general formula for a cut into 2x3? thirds along one direction (r=3, 4 T points)
def om(nx,ny):
    f=lambda n:(np.cos(np.pi*np.outer(np.arange(n)+.5,np.arange(n))/n)*np.sqrt(np.where(np.arange(n)==0,1,2)/n),(2*np.sin(np.pi*np.arange(n)/n/2))**2)
    (U,a),(V,c)=f(nx),f(ny);W=np.kron(U,V);e=np.sqrt(np.add.outer(a,c).ravel());return (W*e)@W.T,np.log(e[1:]).sum()
def gen(L,cx,cy):
    N=L*L;A,la=om(L,L);O=np.zeros((N,N));lb=0;z=.5*np.log(N)
    for i in range(cx):
        for j in range(cy):
            h,w=L//cx,L//cy;o,l=om(h,w);lb+=l;z-=.5*np.log(h*w);I=(np.arange(i*h,(i+1)*h)[:,None]*L+np.arange(j*w,(j+1)*w)).ravel();O[np.ix_(I,I)]=o
    return -z-.5*la-.5*lb+np.linalg.slogdet((A+O)/2+np.ones((N,N))/N)[1]
kX=2*T+D
for cx,cy,mult in((3,1,6),(3,2,6),(3,3,6)):
    l=np.array([12,18,24,30,36,48,60]);y=[gen(L,cx,cy) for L in l];X=np.c_[l**0,l,np.log(l),1/l,1/l**2]
    r_=cx*cy;nT=2*(cx-1)+2*(cy-1);nX=(cx-1)*(cy-1);print(cx,cy,'lattice k %.4f formula %.4f'%(np.linalg.lstsq(X,y,rcond=None)[0][2],(r_-1)/2+nT/32+nX*kX))
