// Exhaust all random choices of the actual reference kernels in a
// fixed decorated-length block. The three-site chain has one deleted
// and one shared bond. Each side has one tagged letter, physical or
// diagonal. Gamma=1/2 makes all graph probabilities dyadic.
#include "../ddwords/word.hpp"
#include <cassert>
#include <iostream>
#include <map>

using namespace ddwords;
constexpr int N=3;
constexpr double gamma0=.5, t0=.625;
const Grid grid(N,1,false);
using Lists=std::array<Proposal,2>;
using Matrix=std::vector<std::vector<double>>;

struct Tape {
    unsigned bits;
    int doubles;  // Four-way choices precede the binary component colors.
    int used=0;
    std::uint64_t operator()() {
        int width=doubles>0?2:1;
        --doubles;
        unsigned index=bits&((1u<<width)-1);
        bits>>=width;
        used+=width;
        assert(used<24);
        return std::uint64_t(index)<<(64-width);
    }
};

int key(const Lists& sides,int join) {
    int k=join;
    for (const auto& w:sides) {
        for (int v:w.initial) k=2*k+v;
        k=8*k+2*w.list[0].tag+w.list[0].flip;
    }
    return k;
}

struct Item {
    Lists sides;
    int join;
    State physical;
    double mass=1., reference=1.;
    Item(const Lists& pair,int j):sides(pair),join(j) {
        for (int k:{0,1}) {
            auto& w=physical[k];
            sides[k].strip(w);
            w.evaluate(grid,t0);
            auto v=sides[k].list[0];
            const double lambda=w.dd.lambda;
            auto diag=[](const Vec& z) {
                return 2*((z[0]==z[1])+(z[1]==z[2])+(z[4]==z[5]));
            };
            Vec z=w.initial;
            const double a=diag(z);
            double Q=1-a/lambda;
            if (!v.flip) {
                mass*=std::exp(t0*a)*Q*2/lambda;
                reference*=2;
            } else {
                auto [u,r]=grid.sites(v.tag);
                z[u]^=1; z[r]^=1;
                const double b=diag(z);
                const double D=std::exp(t0*a)*(a==b?t0:std::expm1(t0*(b-a))/(b-a));
                mass*=gamma0*D*Q*(1-b/lambda);
                reference*=gamma0;
            }
        }
    }
};

std::vector<Item> states;
std::map<int,int> index_of;
void enumerate() {
    for (int j:{0,1}) for (int bits=0;bits<64;++bits)
    for (int l:{0,2,3}) for (int r:{0,2,3}) for (int fl:{0,1}) for (int fr:{0,1}) {
        Move m;
        bool valid=true;
        for (int s:{0,1}) {
            auto& z=m.side[s].initial;
            for (int i=0;i<6;++i) z.push_back((bits>>((i+s*j*N)%6))&1);
            int tag=s?r:l, flip=s?fr:fl;
            auto [a,b]=grid.sites(tag);
            if (flip) { z[a]^=1; z[b]^=1; }
            else if (z[a]!=z[b]) valid=false;
            m.side[s].list.push_back({tag,flip});
        }
        if (!valid) continue;
        m.orient(grid,j,true);
        int id=key(m.side,j);
        if (index_of.emplace(id,int(states.size())).second)
            states.emplace_back(m.side,j);
    }
}

// Prefix-free enumeration. The random-draw count can depend on earlier
// graph choices. Once a prefix is consumed, all suffixes have one outcome.
void visit(const Item& x,std::vector<double>& row,bool paint,unsigned prefix,int len) {
    Move m;
    m.side=x.sides;
    int j=x.join;
    Tape rng{prefix,paint?2-x.sides[0].list[0].flip-x.sides[1].list[0].flip:0};
    if (paint) m.recolor(grid,j,gamma0,rng);
    else m.exchange(grid,j,rng);
    if (rng.used==len) {
        row.at(index_of.at(key(m.side,j)))+=std::ldexp(1.,-len);
    } else {
        assert(rng.used>len);
        visit(x,row,paint,prefix,len+1);
        visit(x,row,paint,prefix|(1u<<len),len+1);
    }
}

int main() {
    enumerate();
    const int n=int(states.size());
    Matrix g(n,std::vector<double>(n)),e=g,k=g;
    for (int i=0;i<n;++i) {
        visit(states[i],g[i],true,0,0);
        visit(states[i],e[i],false,0,0);
    }
    for (int i=0;i<n;++i) for (int u=0;u<n;++u)
        if (g[i][u] || e[i][u]) for (int j=0;j<n;++j)
            k[i][j]+=.5*(g[i][u]*e[u][j]+e[i][u]*g[u][j]);
    double err=0,uncorrected=0;
    int transitions=0,switches=0;
    for (int i=0;i<n;++i) {
        double norm=0;
        for (int j=0;j<n;++j) if (k[i][j]) {
            ++transitions;
            auto& x=states[i]; auto& y=states[j];
            switches+=x.join!=y.join;
            assert(g[i][j]*x.reference==g[j][i]*y.reference);
            assert(e[i][j]*x.reference==e[j][i]*y.reference);
            assert(k[i][j]*x.reference==k[j][i]*y.reference);
            double loga=0;
            for (int s:{0,1}) loga+=y.physical[s].dd.correction(x.physical[s].dd,t0,1);
            double f=x.mass*k[i][j], b=y.mass*k[j][i];
            uncorrected=std::max(uncorrected,std::abs(f-b)/std::max(f,b));
            f*=std::min(1.,std::exp(loga));
            b*=std::min(1.,std::exp(-loga));
            err=std::max(err,std::abs(f-b)/std::max(f,b));
            norm+=k[i][j];
        }
        assert(norm==1.);
    }
    std::cout<<n<<" states, "<<transitions<<" directed entries, "<<switches
             <<" sector changes. Maximum relative flux error before / after DD correction "
             <<uncorrected<<" / "<<err<<std::endl;
    assert(err<1.e-11 && uncorrected>.1 && switches>0);
}
