#pragma once
#include "divided.hpp"
#include <array>
#include <cstdint>
#include <utility>
#include <random>

namespace ddwords {
using RNG=std::mt19937_64;
using Vec=std::vector<int>;
inline double unit(auto& rng) { return (double(rng()>>12)+.5)*0x1p-52; }

struct Grid {
    struct Edge { int a,b; bool cut; };
    int n,parts;
    Vec part;
    std::vector<Edge> edges;
    std::vector<Vec> near;
    Grid(int w,int h,bool quad):n(w*h),parts(quad?4:2),part(n),near(2*n) {
        for (int i=0;i<n;++i) part[i]=(i%w>=w/2)+2*(quad && i/w>=h/2);
        auto add=[&](int i,int j) {
            bool cut=part[i]!=part[j];
            edges.push_back({i,j,cut});
            for (int copy=0;copy<=(cut?0:1);++copy)
                for (int k:{i,j}) near[copy*n+k].push_back(2*(int(edges.size())-1)+copy);
        };
        for (int i=0;i<n;++i) {
            if (i%w+1<w) add(i,i+1);
            if (i+w<n) add(i,i+w);
        }
    }
    std::pair<int,int> sites(int tag) const {
        auto e=edges[tag/2];
        return {e.a+(tag&1)*n,e.b+(tag&1)*n};
    }
};

struct DSU {
    Vec p,c;
    int node() { p.push_back(-1); return int(p.size())-1; }
    void start(int n) { p.assign(n,-1); }
    int root(int a) {
        while (p[a]>=0) {
            if (p[p[a]]>=0) p[a]=p[p[a]];
            a=p[a];
        }
        return a;
    }
    void link(int a,int b) {
        a=root(a); b=root(b);
        if (a==b) return;
        if (p[a]>p[b]) std::swap(a,b);
        p[a]+=p[b]; p[b]=a;
    }
    void color(auto& rng) {
        c.resize(p.size());
        for (int i=0;i<int(p.size());++i) if (p[i]<0) c[i]=int(rng()>>63);
    }
    int bit(int v) { return c[root(v)]; }
};

// The diagonal of the shifted generator is twice the number of
// aligned tagged bonds. Only neighbors of flipped sites can change it.
struct Position {
    const Grid& grid;
    Vec z;
    int aligned=0;
    Position(const Grid& grid,const Vec& initial):grid(grid),z(initial) {
        for (auto e:grid.edges) {
            aligned+=z[e.a]==z[e.b];
            aligned+=!e.cut && z[e.a+grid.n]==z[e.b+grid.n];
        }
    }
    int x() const { return 2*aligned; }
    void hop(int tag) {
        auto [a,b]=grid.sites(tag);
        for (int v:{a,b}) {
            z[v]^=1;
            for (int l:grid.near[v]) {
                auto [i,j]=grid.sites(l);
                aligned+=z[i]==z[j]?1:-1;
            }
        }
    }
    int diagonal(RNG& rng) const {
        for (;;) {
            int l=int(unit(rng)*(2*grid.edges.size()));
            auto [a,b]=grid.sites(l);
            if (z[a]==z[b] && !(grid.edges[l/2].cut && (l&1))) return l;
        }
    }
};

// One word of H_A tensor I + I tensor H_B. The low bit identifies
// the replica. All other bits encode the spatial bond.
struct Word {
    Vec initial,tags;
    DD dd;
    Vec counts(const Grid& grid) const {
        Position pos(grid,initial);
        Vec histogram(4*grid.edges.size()+1);
        ++histogram[pos.x()];
        for (int tag:tags) {
            pos.hop(tag);
            ++histogram[pos.x()];
        }
        return histogram;
    }
    void evaluate(const Grid& grid,double t) {
        dd.evaluate(counts(grid),t);
    }
};
using State=std::array<Word,2>;

struct Letter { int tag,flip; };
struct Proposal {
    Vec initial;
    std::vector<Letter> list;
    void lift(const Grid& g,const Word& w,RNG& rng) {
        initial=w.initial;
        Position pos(g,initial);
        list.clear();
        // Per gap, each available diagonal letter has probability
        // 2/lambda. A stop has probability (lambda-x)/lambda.
        for (int k=0;k<=w.dd.order;++k) {
            while (unit(rng)*w.dd.lambda<pos.x()) {
                list.push_back({pos.diagonal(rng),0});
                if (list.size()>50000000) throw std::length_error("proposal too large");
            }
            if (k==w.dd.order) break;
            int tag=w.tags[k];
            list.push_back({tag,1});
            pos.hop(tag);
        }
    }
    void strip(Word& w) const {
        w.initial=initial;
        w.tags.clear();
        for (auto m:list) if (m.flip) w.tags.push_back(m.tag);
    }
};

struct Move {
    std::array<Proposal,2> side;
    DSU g;
    struct Mark { int a,b; };
    std::array<std::vector<Mark>,2> marks;
    std::array<Vec,2> top;

    // Canonical relative spin orientation, using just the midpoint bits.
    bool orient(const Grid& grid,int crossed,bool apply) {
        int n=grid.n;
        Vec z=side[0].initial;
        for (auto v:side[0].list) if (v.flip) {
            auto [a,b]=grid.sites(v.tag);
            z[a]^=1; z[b]^=1;
        }
        Vec count(grid.parts),first(grid.parts,-1),flip(grid.parts);
        for (int i=0;i<n;++i) {
            int c=grid.part[i], d=z[i]^z[i+n];
            count[c]+=1-2*d;
            if (first[c]<0) first[c]=d;
        }
        for (int c=0;c<grid.parts;++c) flip[c]=count[c]<0 || (count[c]==0 && first[c]);
        if (apply) for (int i=0;i<n;++i) {
            int f=flip[crossed?0:grid.part[i]];
            side[0].initial[n+i]^=f;
            side[1].initial[(1-crossed)*n+i]^=f;
        }
        return !crossed || std::all_of(flip.begin(),flip.end(),[&](int f){return f==flip[0];});
    }

    // Gibbs recoloring for a fixed ordered list of tagged bonds.
    void recolor(const Grid& grid,int crossed,double gamma,auto& rng) {
        const int n=grid.n;
        g.start(4*n);
        for (int s:{0,1}) {
            auto& w=side[s];
            auto& v=top[s];
            v.resize(2*n);
            for (int i=0;i<2*n;++i) v[i]=s*2*n+i;
            Vec z=w.initial;
            auto& rec=marks[s]; rec.clear();
            for (auto m:w.list) {
                auto [i,j]=grid.sites(m.tag);
                const double r=m.flip?(z[i]==z[j]?0.:gamma):2*unit(rng);
                int in=v[i];
                if (r<gamma) {
                    g.link(v[i],v[j]);
                    v[i]=v[j]=g.node();
                } else if (r<2*gamma) std::swap(v[i],v[j]);
                else g.link(v[i],v[j]);
                rec.push_back({in,v[i]});
                if (m.flip) { z[i]^=1; z[j]^=1; }
            }
        }
        for (int i=0;i<2*n;++i) g.link(top[0][i],top[1][(i+crossed*n)%(2*n)]);
        g.color(rng);
        for (int s:{0,1}) {
            auto& w=side[s];
            for (int i=0;i<2*n;++i) w.initial[i]=g.bit(s*2*n+i);
            for (int k=0;k<int(w.list.size());++k) {
                auto m=marks[s][k];
                w.list[k].flip=g.bit(m.a)^g.bit(m.b);
            }
        }
        orient(grid,crossed,true);
    }

    // Exchange a connected set of disagreement segments. This uses
    // ordinal adjacency only. A shared diagonal letter with one
    // disagreement must travel to the opposite copy if that bit swaps.
    void exchange(const Grid& grid,int& crossed,auto& rng) {
        const int n=grid.n;
        const bool compatible=orient(grid,crossed,false);
        g.start(2+2*n);
        for (int s:{0,1}) {
            auto& v=top[s]; v.assign(n,-1);
            auto& w=side[s];
            for (int i=0;i<n;++i) if (w.initial[i]!=w.initial[i+n]) v[i]=2+n*s+i;
            auto& rec=marks[s]; rec.clear();
            for (auto m:w.list) {
                auto [i,j,cut]=grid.edges[m.tag/2];
                int a=v[i], b=v[j];
                if (m.flip) {
                    if (a<0) a=v[i]=g.node(); else v[i]=-1;
                    if (b<0) b=v[j]=g.node(); else v[j]=-1;
                }
                if (a>=0 && b>=0) g.link(a,b);
                const int movable=m.flip || ((a<0)!=(b<0)) ? std::max(a,b) : -1;
                if (cut && movable>=0) g.link(movable,s);
                rec.push_back({movable,0});
            }
        }
        for (int i=0;i<n;++i) {
            int a=top[0][i], b=top[1][i];
            if ((a<0)!=(b<0)) throw std::logic_error("invalid seam");
            if (a>=0) g.link(a,b);
        }
        const int change=compatible && g.root(0)!=g.root(1) && (rng()>>63);
        g.color(rng);
        g.c[g.root(0)]=0; g.c[g.root(1)]=change;
        for (int s:{0,1}) {
            auto& w=side[s];
            const int invert=s*change;
            for (int i=0;i<n;++i)
                if (g.bit(2+s*n+i)!=invert) std::swap(w.initial[i],w.initial[n+i]);
            for (int k=0;k<int(w.list.size());++k) {
                int a=marks[s][k].a;
                if (a>=0 && g.bit(a)!=invert) w.list[k].tag^=1;
            }
        }
        crossed^=change;
    }

    // A fair choice of order pairs the composition with its reverse.
    // The reference weights Gamma^q 2^(n-q) cancel. The remaining
    // quotient is the product of the two scaled DD corrections.
    struct Step { int trial; bool accepted; double probability; };
    Step sweep(const Grid& grid,State& old,State& next,int& crossed,
               double t,double gamma,RNG& rng) {
        for (int s:{0,1}) side[s].lift(grid,old[s],rng);
        int trial=crossed;
        const bool first=rng()>>63;
        if (first) exchange(grid,trial,rng);
        recolor(grid,trial,gamma,rng);
        if (!first) exchange(grid,trial,rng);
        double loga=0;
        for (int s:{0,1}) {
            side[s].strip(next[s]);
            next[s].evaluate(grid,t);
            loga+=next[s].dd.correction(old[s].dd,t,int(side[s].list.size()));
        }
        if (!std::isfinite(loga)) throw std::runtime_error("nonfinite ratio");
        double a=std::exp(std::min(0.,loga));
        bool accept=unit(rng)<a;
        if (accept) {
            old.swap(next);
            crossed=trial;
        }
        return {trial,accept,a};
    }
};
}
