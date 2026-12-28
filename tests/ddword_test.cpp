// Independent checks of tagged words and their DD proposal.
#include "../ddwords/word.hpp"
#include <cassert>
#include <iostream>

using namespace ddwords;

// Positive power series of the exponential, summed in real arithmetic. With a=min x and y=x-a,
// D = exp(ta) sum_m h_m(y) t^(m+q)/(m+q)!, where h_m is the complete homogeneous polynomial of degree m.
// The recurrence v_m += (y/s) v_{m-1}, once per node, gives v_m = h_m(y) s^-m, and Poisson weights of mean st remain.
double direct(Vec nodes,double t) {
    const int q=int(nodes.size())-1;
    const int a=*std::min_element(nodes.begin(),nodes.end());
    const int top=*std::max_element(nodes.begin(),nodes.end())-a;
    const double s=top+(q+1)/t, mean=s*t;
    const int count=int(mean+16*std::sqrt(mean)+128);
    std::vector<double> v(count+1);
    v[0]=1;
    for (int x:nodes) if (x>a)
        for (int m=1;m<=count;++m) v[m]+=(x-a)/s*v[m-1];
    double sum=0;
    for (int m=count;m>=0;--m)
        sum+=v[m]*std::exp((m+q)*std::log(mean)-mean-std::lgamma(m+q+1.));
    return t*a+mean-q*std::log(s)+std::log(sum);
}

double fast(Vec nodes,double t) {
    Vec h(*std::max_element(nodes.begin(),nodes.end())+1);
    for (int v:nodes) ++h[v];
    DD a;
    a.evaluate(h,t);
    return a.log_value(h,t);
}

// Enumerate every possible shuffle for a fixed pair of small words.
double shuffle_sum(const Vec& a,const Vec& b,int i,int j,Vec nodes,double t) {
    nodes.push_back(a[i]+b[j]);
    bool x=i+1<int(a.size()), y=j+1<int(b.size());
    if (!x && !y) return std::exp(fast(nodes,t));
    double sum=0;
    if (x) sum+=shuffle_sum(a,b,i+1,j,nodes,t);
    if (y) sum+=shuffle_sum(a,b,i,j+1,nodes,t);
    return sum;
}

void divided(RNG& rng) {
    double worst=0,sh=0;
    for (int k=0;k<150;++k) {
        double t=(1+rng()%8)*.25;
        Vec a(1+rng()%140);
        for (int& v:a) v=2*(rng()%40);
        worst=std::max(worst,std::abs(fast(a,t)-direct(a,t)));
        for (int& v:a) v+=896;
        worst=std::max(worst,std::abs(fast(a,t)-direct(a,t)));
        a.resize(1+rng()%4);
        for (int& v:a) v=rng()%8;
        Vec b(1+rng()%4);
        for (int& v:b) v=rng()%5;
        sh=std::max(sh,std::abs(direct(a,t)+direct(b,t)-
                                std::log(shuffle_sum(a,b,0,0,{},t))));
    }
    std::cout<<"300 comparisons with the power series, max log error "<<worst
             <<"\n150 shuffled products, max log error "<<sh<<"\n";
    assert(worst<2.e-10 && sh<2.e-10);
}

// Independently replay physical and diagonal letters. Accumulate the
// forward probability of the exact marked lift, including each stop.
double replay(const Grid& grid,const Proposal& a,const Word& w,double t,Vec& end) {
    assert(a.initial==w.initial);
    Vec z=a.initial, nodes;
    auto energy=[&]() {
        int sum=0;
        for (auto edge:grid.edges) {
            for (int r=0;r<=(edge.cut?0:1);++r)
                sum+=2*(z[edge.a+r*grid.n]==z[edge.b+r*grid.n]);
        }
        return sum;
    };
    double logp=0;
    nodes.push_back(energy());
    for (auto m:a.list) {
        auto [i,j]=grid.sites(m.tag);
        assert(!grid.edges[m.tag/2].cut || !(m.tag&1));
        if (m.flip) {
            assert(m.tag==w.tags.at(nodes.size()-1));
            logp+=std::log1p(-nodes.back()/w.dd.lambda);
            z[i]^=1; z[j]^=1;
            nodes.push_back(energy());
        } else {
            assert(z[i]==z[j]);
            logp+=std::log(2./w.dd.lambda);
        }
    }
    logp+=std::log1p(-nodes.back()/w.dd.lambda);
    end=z;
    assert(int(nodes.size())==w.dd.order+1);
    // Target times marked lift divided by Gamma^q 2^(n-q).
    return fast(nodes,t)+logp-(a.list.size()-w.tags.size())*std::log(2.);
}

double verify(const Grid& grid,const Move& m,const State& w,int join,double t) {
    std::array<Vec,2> z;
    double v=0;
    for (int s:{0,1}) v+=replay(grid,m.side[s],w[s],t,z[s]);
    for (int i=0;i<2*grid.n;++i)
        assert(z[0][i]==z[1][(i+join*grid.n)%(2*grid.n)]);
    return v;
}

void proposals(const Grid& grid,RNG& rng) {
    double t=.85;
    const int n=grid.n;
    int j=0, changes=0;
    State x,y;
    for (auto& w:x) { w.initial.assign(2*n,0); w.evaluate(grid,t); }
    Move m;
    for (int k=0;k<1000;++k) {
        for (int s:{0,1}) m.side[s].lift(grid,x[s],rng);
        double a=verify(grid,m,x,j,t);
        int old=j;
        if (k%2) m.exchange(grid,j,rng);
        m.recolor(grid,j,.8,rng);
        if (!(k%2)) m.exchange(grid,j,rng);
        double delta=0;
        for (int s:{0,1}) {
            m.side[s].strip(y[s]);
            y[s].evaluate(grid,t);
            delta+=y[s].dd.correction(x[s].dd,t,int(m.side[s].list.size()));
        }
        double b=verify(grid,m,y,j,t);
        assert(std::abs(b-a-delta)<2.e-9);
        if (std::log(unit(rng))<delta) x.swap(y); else j=old;
        changes+=old!=j;
    }
    assert(changes>0);
}

int main() {
    RNG rng(714333);
    divided(rng);
    for (auto& g:{Grid(2,1,false),Grid(2,2,true),Grid(3,3,true),Grid(4,3,false)})
        proposals(g,rng);
    std::cout<<"4000 marked lifts, ratios and join constraints passed\n";
}
