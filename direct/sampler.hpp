#pragma once
// Direct sampler for ground-state overlaps of two Hamiltonians, trial state |+>.
//
// Two replicas carry |A>=exp(-beta H1/2)|+> and |B>=exp(-beta H2/2)|+>. For a region R of sites
//     Z_R = <A|<B| SWAP_R |A>|B>,     F_beta = Z_all / Z_empty .
// A configuration consists of the states s[0], s[1] of A and B on the left of the interface and four open operator
// sequences AL, BL, AR, BR, each read outwards from the interface. The sequences on the right start from the states in which
// the sites of R have been interchanged. Every operator stays with its own Hamiltonian, so that a change of R leaves the
// sequences alone. The chain samples sum_R eta_R |w_R| and records the share Y_R of every R in each measurement.
#include "divided.hpp"
#include "model.hpp"
#include <array>
#include <istream>
#include <ostream>
#include <random>
#include <unordered_map>
namespace direct {
using Ops=std::vector<int>;
struct Options {
    double beta=8; int local=-1; double block=1; bool blocks=true,moves=true,cluster=false; int regions=0; bool pair=false,pieces=false,slide=true; double compose=.1;
};
struct Weight { double ln=-INFINITY; cplx phase=1; };
class Sampler {
public:
    enum { SINGLE,PAIR,SWAP,CYCLE,LOOP,SEGMENT,STRADDLE,SLIDE,FLIP,NMOVE };
    static const char* name(int k) { static const char* s[]={"single","pair","swap","cycle","loop","segment","straddle","slide","flip"}; return s[k]; }
    long tried[NMOVE]={},taken[NMOVE]={};
    std::vector<Bits> regions; std::vector<double> eta; std::vector<double> share; std::vector<cplx> signed_share; int current=0;
    Bits s[2]; std::array<Ops,4> op; std::array<Weight,4> w;
    Sampler(const Model& m,const Options& o,uint64_t seed):M(m),opt(o),t(o.beta/2),rng(seed) {
        make_regions(); eta.assign(regions.size(),0.); if (opt.blocks) make_blocks();
        if (opt.cluster) make_clusters();
        const int start=int(seed%3);                         // random, annealed, annealed with random relative orientations
        for (int a=0;a<2;++a) for (int i=0;i<M.n;++i) if (rng()>>63) s[a].flip(i);
        if (start) {
            anneal(s[0]); s[1]=s[0];
            if (start==2) for (int p=0;p<M.parts;++p) if (rng()>>63) for (int i=0;i<M.n;++i) if (M.part[i]==p) s[1].flip(i);
        }
        if (!opt.cluster || opt.moves || opt.blocks) for (int h=0;h<4;++h) w[h]=weight(h&1,begin(h,s,regions[0]),op[h]);
    }
    int nblocks() const { return int(blocks.size()); }
    int length() const { return int(op[0].size()+op[1].size()+op[2].size()+op[3].size()); }
    double unit() { return (double(rng()>>12)+.5)*0x1p-52; }
    void sweep() {
        const int nl=opt.local>=0?opt.local:2*M.n;
        if (opt.moves) for (int i=0;i<nl;++i) move();
        if (opt.blocks && !blocks.empty()) heat_bath(std::max(1,int(std::ceil(opt.block*2*blocks.size()))));
        if (opt.cluster) cluster(); else connect();
    }
    // Draw R from its conditional distribution and record all the shares.
    void connect() {
        const int K=int(regions.size()); static thread_local std::vector<Weight> a,b; static thread_local std::vector<Bits> u,v;
        a.resize(K); b.resize(K); u.resize(K); v.resize(K); share.resize(K); signed_share.resize(K); double top=-INFINITY;
        std::unordered_map<Bits,int,Hash> seen;              // the swap acts only where the two states differ
        const Bits d=s[0]^s[1];
        for (int k=0;k<K;++k) {
            u[k]=begin(2,s,regions[k]); v[k]=begin(3,s,regions[k]);
            auto it=seen.emplace(d&regions[k],k);
            if (!it.second) { a[k]=a[it.first->second]; b[k]=b[it.first->second]; }
            else { a[k]=weight(0,u[k],op[2]); b[k]=weight(1,v[k],op[3]); }
            share[k]=eta[k]+a[k].ln+b[k].ln; top=std::max(top,share[k]);
        }
        double z=0; for (auto& y:share) { y=std::isfinite(y)?std::exp(y-top):0.; z+=y; }
        const cplx left=w[0].phase*w[1].phase;
        for (int k=0;k<K;++k) { share[k]/=z; signed_share[k]=share[k]*left*std::conj(a[k].phase*b[k].phase); }
        double x=unit(); int k=0; for (int i=0;i<K;++i) { if (share[i]<=0) continue; k=i; if ((x-=share[i])<0) break; }
        current=k; w[2]=a[k]; w[3]=b[k];
    }
    void save(std::ostream& o) const {
        o.precision(17); o<<current<<'\n'; for (auto& b:s) { for (auto x:b.w) o<<x<<' '; o<<'\n'; }
        for (auto& v:op) { o<<v.size(); for (int j:v) o<<' '<<j; o<<'\n'; }
        o<<eta.size(); for (double e:eta) o<<' '<<e; o<<'\n'<<rng<<'\n';
    }
    void load(std::istream& in) {
        in>>current; for (auto& b:s) for (auto& x:b.w) in>>x;
        for (auto& v:op) { size_t k; in>>k; v.resize(k); for (int& j:v) in>>j; }
        size_t k; in>>k; if (k!=eta.size()) throw std::runtime_error("checkpoint belongs to other regions"); for (double& e:eta) in>>e;
        in>>rng; if (!in) throw std::runtime_error("bad checkpoint");
        if (!opt.cluster || opt.moves || opt.blocks) for (int h=0;h<4;++h) w[h]=weight(h&1,begin(h,s,regions[current]),op[h]);
    }
    Weight weight(int a,Bits y,const Ops& o) const {
        const Ham& H=M.h[a]; static thread_local std::vector<double> x; x.clear();
        double e=H.energy(y); x.push_back(-e); Weight r; r.ln=0;
        for (int j:o) {
            const cplx d=-H.amp(j,y); const double m=std::abs(d);
            if (m<1e-14) { r.ln=-INFINITY; return r; }
            r.ln+=std::log(m); r.phase*=d/m; e+=H.hop_energy(j,y); M.hop(y,j); x.push_back(-e);
        }
        r.ln+=log_divided(x.data(),int(x.size()),t); return r;
    }
    static Bits begin(int h,const Bits* s,const Bits& R) {
        if (h<2) return s[h];
        const Bits d=(s[0]^s[1])&R; return s[h-2]^d;
    }
    // One update of the local type. Changes confined to one sequence may be composed: the number of steps is drawn
    // beforehand and only the final sequence is tested, which allows passage through words of zero weight.
    void move() {
        const double u=unit();
        if (u<.70) {
            const int h=pick(4); Ops o=op[h]; double lr=0; int kind=-1,k;
            do { k=propose(h,o,lr); if (k<0) return; kind=k; } while (unit()<opt.compose);
            ++tried[kind]; Weight n=weight(h&1,begin(h,s,regions[current]),o);
            if (std::log(unit())<n.ln-w[h].ln+lr) { op[h].swap(o); w[h]=n; ++taken[kind]; }
        } else if (u<.78) straddle(); else if (u<.90) { if (opt.slide) slide(); } else flip();
    }
private:
    const Model& M; Options opt; double t; std::mt19937_64 rng;
    int pick(int n) { return int(unit()*n); }
    int distance() { static const double k[3]={.7,3,12}; return int(-std::log(unit())*k[pick(3)]); }
    void make_regions() {
        // Nested regions. Sites are added piece by piece of the severed system.
        std::vector<int> o(M.n); std::iota(o.begin(),o.end(),0);
        std::stable_sort(o.begin(),o.end(),[&](int a,int b) { return M.part[a]<M.part[b]; });
        Bits R; regions.push_back(R);
        if (opt.pieces) { for (int i=0;i<M.n;++i) { R.set(o[i]); if (i+1==M.n || M.part[o[i+1]]!=M.part[o[i]]) regions.push_back(R); } return; }
        const int K=opt.pair?1:(opt.regions>0?std::min(opt.regions,M.n):M.n);
        for (int k=1,i=0;k<=K;++k) { for (;i<(long(k)*M.n+K-1)/K;++i) R.set(o[i]); regions.push_back(R); }
    }
    void anneal(Bits& y) {
        const Ham& H=M.h[0]; std::vector<std::vector<int>> with(M.n);
        for (int k=0;k<int(H.diag.size());++k) for (int i=0;i<M.n;++i) { if (H.diag[k].i>=0) { with[H.diag[k].i].push_back(k); if (H.diag[k].k>=0) with[H.diag[k].k].push_back(k); break; } if (H.diag[k].z[i]) with[i].push_back(k); }
        for (int k=0;k<200;++k) { const double T=3*std::pow(.02,k/199.); for (int v=0;v<M.n;++v) { const int i=pick(M.n); double d=0; for (int l:with[i]) d+=(H.diag[l].odd(y)?2:-2)*H.diag[l].c.real(); if (std::log(unit())<-d/T) y.flip(i); } }
    }
    // Proposals within one sequence. Returns the kind, or -1 for a null move, and multiplies in the Hastings factor.
    int propose(int h,Ops& o,double& lr) {
        const auto& G=M.h[h&1].allowed; const int g=int(G.size()),q=int(o.size()); if (!g) return -1;
        const double u=unit();
        if (u<.25) {                                          // one operator, near the free end
            const int d=distance();
            if (rng()>>63) { if (d>q) return -1; o.insert(o.end()-d,G[pick(g)]); lr+=std::log(double(g)); }
            else { if (d>=q) return -1; o.erase(o.end()-1-d); lr-=std::log(double(g)); }
            return SINGLE;
        }
        if (u<.60) {                                          // two equal operators
            const int d=1+distance();
            if (rng()>>63) { const int p=pick(q+2); if (p+d>=q+2) return -1; const int j=G[pick(g)]; o.insert(o.begin()+p,j); o.insert(o.begin()+p+d,j); lr+=std::log(double(g)); }
            else { if (q<2) return -1; const int p=pick(q); if (p+d>=q || o[p]!=o[p+d]) return -1; o.erase(o.begin()+p+d); o.erase(o.begin()+p); lr-=std::log(double(g)); }
            return PAIR;
        }
        if (u<.74) { if (q<2) return -1; const int p=pick(q),d=1+distance(); if (p+d>=q || o[p]==o[p+d]) return -1; std::swap(o[p],o[p+d]); return SWAP; }
        if (u<.92) {                                          // part of a cycle replaced by the rest, with spectators
            const auto& C=M.cycles[h&1]; if (C.empty()) return -1;
            const auto& c=C[pick(int(C.size()))]; const int l=int(c.size()),r=pick(l+1),z=distance(),n=r+z; if (n>q) return -1;
            const int p=pick(q-n+1); Ops win(o.begin()+p,o.begin()+p+n),out; std::vector<char> mark(n),used(l);
            for (int k=0;k<r;) { int i=pick(n); if (!mark[i]) { mark[i]=1; ++k; } }
            for (int i=0;i<n;++i) if (mark[i]) { int k=int(std::find(c.begin(),c.end(),win[i])-c.begin()); if (k==l || used[k]) return -1; used[k]=1; }
            Ops in; for (int k=0;k<l;++k) if (!used[k]) in.push_back(c[k]);
            for (int i=int(in.size());i>1;--i) std::swap(in[i-1],in[pick(i)]);
            const int f=int(in.size()),n2=f+z; std::vector<char> place(n2); for (int k=0;k<f;) { int i=pick(n2); if (!place[i]) { place[i]=1; ++k; } }
            int a=0,b=0; for (int i=0;i<n2;++i) { if (place[i]) out.push_back(in[a++]); else { while (mark[b]) ++b; out.push_back(win[b++]); } }
            o.erase(o.begin()+p,o.begin()+p+n); o.insert(o.begin()+p,out.begin(),out.end());
            lr+=std::lgamma(f+1.)-std::lgamma(r+1.); return CYCLE;
        }
        if (q<2) return -1;                                   // exchange of parts beginning and ending at the same states
        std::vector<Bits> y(q+1); y[0]=Bits(); for (int i=0;i<q;++i) y[i+1]=y[i]^M.perm[o[i]];
        std::unordered_map<Bits,int,Hash> id; std::vector<std::vector<int>> at;
        for (int i=0;i<=q;++i) { auto it=id.emplace(y[i],int(at.size())); if (it.second) at.emplace_back(); at[it.first->second].push_back(i); }
        const bool loop=u<.96; std::vector<int> ok; for (int i=0;i<int(at.size());++i) if (int(at[i].size())>=(loop?3:2)) ok.push_back(i);
        int i,j,k,l;
        if (loop) {
            if (ok.empty()) return -1; auto& v=at[ok[pick(int(ok.size()))]]; int a[3]; const int m=int(v.size());
            do for (int& e:a) e=pick(m); while (a[0]==a[1]||a[1]==a[2]||a[0]==a[2]);
            std::sort(a,a+3); i=v[a[0]]; j=k=v[a[1]]; l=v[a[2]];
        } else {
            if (ok.size()<2) return -1; int a=pick(int(ok.size())),b=pick(int(ok.size())-1); b+=b>=a;
            auto two=[&](std::vector<int>& v,int& x1,int& x2) { int c=pick(int(v.size())),d=pick(int(v.size())-1); d+=d>=c; x1=v[std::min(c,d)]; x2=v[std::max(c,d)]; };
            int a1,a2,b1,b2; two(at[ok[a]],a1,a2); two(at[ok[b]],b1,b2);
            if (a1<b1 && b1<a2 && a2<b2) { i=a1; j=b1; k=a2; l=b2; } else if (b1<a1 && a1<b2 && b2<a2) { i=b1; j=a1; k=b2; l=a2; } else return -1;
        }
        Ops n(o.begin(),o.begin()+i); n.insert(n.end(),o.begin()+k,o.begin()+l); n.insert(n.end(),o.begin()+j,o.begin()+k); n.insert(n.end(),o.begin()+i,o.begin()+j); n.insert(n.end(),o.begin()+l,o.end());
        o.swap(n); return loop?LOOP:SEGMENT;
    }
    int partner(const Bits& m,int l) const { const Bits& R=regions[current]; const Bits x=m&R; return !x.any()?2+l:(x==m?3-l:-1); }
    void finish(int kind,int l,int r,Bits y,Ops& a,Ops& c,double lr) {
        Bits n[2]={s[0],s[1]}; n[l]=y; const Weight p=weight(l,y,a),q=weight(r&1,begin(r,n,regions[current]),c); ++tried[kind];
        if (std::log(unit())<p.ln+q.ln-w[l].ln-w[r].ln+lr) { s[l]=y; op[l].swap(a); op[r].swap(c); w[l]=p; w[r]=q; ++taken[kind]; }
    }
    void straddle() {                                         // two equal operators on opposite sides of the interface
        const int l=pick(2); const auto& G=M.h[l].allowed; if (G.empty()) return; const int j=G[pick(int(G.size()))],r=partner(M.perm[j],l); if (r<0) return;
        const size_t a1=distance(),a2=distance(); Ops a=op[l],c=op[r];
        if (rng()>>63) { if (a1>a.size()||a2>c.size()) return; a.insert(a.begin()+a1,j); c.insert(c.begin()+a2,j); }
        else { if (a1>=a.size()||a2>=c.size()||a[a1]!=j||c[a2]!=j) return; a.erase(a.begin()+a1); c.erase(c.begin()+a2); }
        finish(STRADDLE,l,r,s[l]^M.perm[j],a,c,0);
    }
    void slide() {                                            // operators nearest the interface pass to the connected sequence
        const int l=pick(2),k=1+distance(),r=(rng()>>63)?2+l:3-l; const bool left=rng()>>63;     // all drawn before looking at the sequences
        Ops a=op[l],c=op[r]; Ops &from=left?c:a,&to=left?a:c; if (k>int(from.size())) return;
        Bits y=s[l]; for (int i=0;i<k;++i) { if (partner(M.perm[from[i]],l)!=r) return; y^=M.perm[from[i]]; }
        Ops m(from.begin(),from.begin()+k); from.erase(from.begin(),from.begin()+k); to.insert(to.begin(),m.rbegin(),m.rend());
        finish(SLIDE,l,r,y,a,c,0);
    }
    void flip() {                                             // states changed along whole paths: sites, pieces of H2, prefixes, everything
        Bits m; const double u=unit();
        if (u<.55) m.set(pick(M.n)); else if (u<.85) { const int p=pick(M.parts); for (int i=0;i<M.n;++i) if (M.part[i]==p) m.set(i); }
        else if (u<.93) m=regions[pick(int(regions.size()))]; else m=M.all;
        const int c=pick(3); Bits n[2]={s[0],s[1]}; if (c!=1) n[0]^=m; if (c!=0) n[1]^=m; std::array<Weight,4> v; double d=0; const Bits& R=regions[current];
        for (int h=0;h<4;++h) { const Bits y=begin(h,n,R); v[h]=y==begin(h,s,R)?w[h]:weight(h&1,y,op[h]); d+=v[h].ln-w[h].ln; }
        ++tried[FLIP]; if (std::log(unit())<d) { s[0]=n[0]; s[1]=n[1]; w=v; ++taken[FLIP]; }
    }
#include "heatbath.inc"
#include "cluster.inc"
};
}
