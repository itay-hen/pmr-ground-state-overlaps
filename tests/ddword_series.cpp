// Slow, independent real recurrence on words produced by the sampler.
// Uses neither complex arithmetic nor a roots-of-unity filter.
#include "../ddwords/word.hpp"
#include <iostream>
#include <iomanip>
using namespace ddwords;

long double series(const Vec& h,const DD& dd,long double t) {
    int lo=0;
    while (!h[lo]) ++lo;
    long double lambda=dd.lambda, s=lambda-lo, mean=s*t;
    int q=dd.order;
    int m=int(std::ceil(mean+16*std::sqrt(mean)+128))-q;
    if (m<0 || m>1000000) throw std::runtime_error("test series range");
    // Successive multiplication by (1-p)/(1-p z) gives normalized
    // complete homogeneous coefficients. The truncated upper tail of
    // the scalar product is at most the Poisson upper tail.
    std::vector<long double> a(m+1);
    a[0]=1;
    for (int x=lo+1;x<int(h.size());++x) if (h[x]) {
        long double p=(x-lo)/s;
        for (int k=0;k<h[x];++k) {
            a[0]*=1-p;
            for (int j=1;j<=m;++j) a[j]=(1-p)*a[j]+p*a[j-1];
        }
    }
    // Form the Poisson sequence relative to its mode and normalize.
    std::vector<long double> b(m+q+1);
    int mode=int(mean);
    b[mode]=1;
    for (int i=mode;i>0;--i) b[i-1]=b[i]*i/mean;
    for (int i=mode+1;i<int(b.size());++i) b[i]=b[i-1]*mean/i;
    long double norm=0,v=0;
    for (long double y:b) norm+=y;
    for (int j=0;j<=m;++j) v+=a[j]*b[j+q];
    return std::log(s*v/norm);
}

int main() {
    for (const double t:{4.,8.}) for (int L:{4,16,24,32,48,64,96}) {
        Grid grid(L,L,true);
        State x,y;
        for (auto& w:x) { w.initial.assign(2*grid.n,0); w.evaluate(grid,t); }
        RNG rng(129963+L);
        Move move;
        int crossed=0;
        int changed=0;
        for (int k=0;k<100000 && changed<32;++k)
            changed+=move.sweep(grid,x,y,crossed,t,.8,rng).accepted;
        if (changed<32) throw std::runtime_error("sample did not move");
        for (auto& w:x) {
            long double reference=series(w.counts(grid),w.dd,t);
            long double error=std::abs(w.dd.log_scaled-reference);
            std::cout<<"beta="<<2*t<<" L="<<L<<" q="<<w.dd.order<<" scaled-log DD error "
                     <<std::setprecision(10)<<error<<std::endl;
            if (!(error<2.e-9)) throw std::runtime_error("series disagreement");
        }
    }
}
