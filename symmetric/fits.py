import glob,json,sys,numpy as np
from estimate import load
def dif(c):
    out={}
    for L in (8,12,16,20,24,32,48,64):
        fs=sorted(glob.glob(f'out/X_{L}x{L}_{L//4}_{c}_*.txt'))
        if len(fs)<3: continue
        nb=5; B=[]
        for le,a in load(fs):
            k=len(a)//nb*nb; m=a[:k].reshape(nb,-1,4).mean(1); m[:,[0,2]]*=np.exp(-le); B+=list(m)
        B=np.array(B);n=len(B); f=lambda s:np.array([-np.log(s[2]/s[3]),-np.log(s[0]/s[1]),-np.log(s[2]/s[3])+np.log(s[0]/s[1])])
        S=B.sum(0);J=np.array([f(S-b) for b in B]); out[L]=(f(S),np.sqrt((n-1)/n*((J-J.mean(0))**2).sum(0)))
    return out
def fit(X,y,s):
    W=X/s[:,None];C=np.linalg.inv(W.T@W);p=C@W.T@(y/s);return p,np.sqrt(np.diag(C)),(((X@p-y)/s)**2).sum()
if __name__=='__main__':
    for c,pred in(('q',1.5),('v',.5)):
        D=dif(c)
        if len(D)<5: continue
        for L in D: print(c,L,'proj %.4f(%.4f) uni %.4f(%.4f) diff %.4f(%.4f)'%tuple(np.ravel(np.c_[D[L]])))
        for mn in(8,12,16,24):
            l=np.array([L for L in D if L>=mn],float);y=np.array([D[int(L)][0] for L in l]);s=np.array([D[int(L)][1] for L in l]);o=l**0;g=np.log(l)
            for nm,X,yy,ss in(('diff a+k lnL',np.c_[o,g],y[:,2],s[:,2]),('diff a+k lnL+c/L',np.c_[o,g,1/l],y[:,2],s[:,2]),('diff a+c/L',np.c_[o,1/l],y[:,2],s[:,2]),('diff a+c/L+d/L2',np.c_[o,1/l,1/l**2],y[:,2],s[:,2]),
              ('uni a+bL',np.c_[o,l],y[:,1],s[:,1]),('uni a+bL+k lnL',np.c_[o,l,g],y[:,1],s[:,1]),('uni a+bL fixed corner',np.c_[o,l],y[:,1]-(.21364 if c=='q' else .0625)*g,s[:,1])):
                if len(l)>X.shape[1]: p,e,x=fit(X,yy,ss);print(' >=%d %-22s'%(mn,nm),' '.join('%.4f(%.4f)'%t for t in zip(p,e)),'chi2 %.1f/%d'%(x,len(l)-X.shape[1]))
