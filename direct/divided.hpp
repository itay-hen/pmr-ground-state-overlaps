#pragma once
// ln of the exponential divided difference exp(t[x_0,...,x_q]) for real nodes, t>0.
// With a=min x, y=x-a and a scale s>max y, geometric variables G_j (ratio y_j/s) and a Poisson variable P (mean s t) give
//   exp(t[x]) = exp(t a + s t) s^-q / prod_j(1-y_j/s) * Pr(P-q-sum G_j = 0).
// The scale solves sum_j 1/(s-y_j)=t, which centres the distribution. The probability is a discrete Fourier sum whose
// aliasing error is bounded by exp(-hK)[Phi(e^h)+Phi(e^-h)], and whose terms have moduli decreasing in the angle.
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace direct {
inline double log_divided(const double* x,int n,double t) {
    const int q=n-1;
    double lo=x[0],hi=x[0];
    for (int i=1;i<n;++i) { lo=std::min(lo,x[i]); hi=std::max(hi,x[i]); }
    if ((hi-lo)*t<1e-13) { double m=0; for (int i=0;i<n;++i) m+=x[i]-lo; return t*(lo+m/n)+q*std::log(t)-std::lgamma(q+1.); }
    double L=hi+n/t;                                       // Newton on 1/f(L)=1/t, f convex and decreasing
    for (int k=0;k<60;++k) {
        double f=0,g=0;
        for (int i=0;i<n;++i) { double z=1/(L-x[i]); f+=z; g+=z*z; }
        double step=(1/f-1/t)*f*f/g; double next=L-step;
        if (!(next>hi)) next=.5*(L+hi);
        bool done=std::abs(next-L)<1e-10*(next-hi); L=next;
        if (done) break;
    }
    const double s=L-lo, mu=s*t;
    static thread_local std::vector<double> r; r.resize(n);
    double lnorm=0,var=mu,rmax=0; int m=0;
    for (int i=0;i<n;++i) { double g=(x[i]-lo)/(L-x[i]); if (g<=0) continue; r[m++]=g; lnorm+=std::log1p(g); var+=g*(1+g); rmax=std::max(rmax,g); }
    const double sd=std::sqrt(var);
    double h=std::min(6/sd,.7*std::log1p(1/rmax)), up=-q*h+mu*std::expm1(h), dn=q*h+mu*std::expm1(-h);
    for (int i=0;i<m;++i) { up-=std::log1p(-r[i]*std::expm1(-h)); dn-=std::log1p(-r[i]*std::expm1(h)); }
    const double big=std::max(up,dn);
    const int K=std::max(8,int(std::ceil((big+.7+std::log(2.51*sd)+31)/h)));
    double sum=1; constexpr int B=8;                        // k=0 term
    for (int k0=1;2*k0<=K;k0+=B) {
        double re[B],im[B],c[B],sn[B],sc[B],ang[B];
        for (int b=0;b<B;++b) { ang[b]=2*M_PI*(k0+b)/K; c[b]=1-std::cos(ang[b]); sn[b]=std::sin(ang[b]); re[b]=1; im[b]=0; sc[b]=0; }
        for (int i=0;i<m;) {
            const int e=std::min(m,i+16);
            for (;i<e;++i) for (int b=0;b<B;++b) {
                const double A=1+r[i]*c[b],D=r[i]*sn[b],u=re[b]*A-im[b]*D; im[b]=re[b]*D+im[b]*A; re[b]=u;
            }
            for (int b=0;b<B;++b) { double z=std::sqrt(re[b]*re[b]+im[b]*im[b]); sc[b]+=std::log(z); re[b]/=z; im[b]/=z; }
        }
        bool stop=false;
        for (int b=0;b<B && 2*(k0+b)<=K;++b) {
            const double mod=std::exp(-mu*c[b]-sc[b]), ph=mu*sn[b]-q*ang[b];
            sum+=(2*(k0+b)==K?1:2)*mod*(std::cos(ph)*re[b]+std::sin(ph)*im[b]);
            if (mod*K<1e-14) { stop=true; break; }
        }
        if (stop) break;
    }
    if (!(sum>0)) throw std::runtime_error("divided difference lost all precision");
    return t*lo+mu-q*std::log(s)+lnorm+std::log(sum/K);
}
}
