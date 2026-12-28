#pragma once
// H = sum_j D_j P_j read from Pauli strings, one term per line: "coeff i P j P ..." with sites numbered from 1.
#include "bits.hpp"
#include <algorithm>
#include <complex>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
namespace direct {
using cplx=std::complex<double>;
struct Term {                                                // c times the product of Z over the sites in z
    Bits z; cplx c; int i=-1,k=-1;                          // i, k: the sites when there are at most two
    bool odd(const Bits& y) const { return i<0?y.odd(z):(k<0?y[i]:y[i]!=y[k]); }
};
inline std::pair<int,int> ends(const Bits& b) {             // first two sites
    int e[2]={-1,-1},c=0; for (int w=0;w<Bits::W && c<2;++w) for (uint64_t x=b.w[w];x && c<2;x&=x-1) e[c++]=64*w+__builtin_ctzll(x); return {e[0],e[1]};
}
struct Ham {                                                 // one Hamiltonian on the common list of permutations
    double shift=0;
    std::vector<Term> diag;                                 // D_0
    std::vector<std::vector<Term>> hop;                     // d_j(y) at the state y before the hop
    std::vector<int> allowed;                               // generators present
    std::vector<std::vector<int>> touched;                  // diagonal terms changing sign under P_j
    cplx amp(int j,const Bits& y) const { cplx s=0; for (auto& a:hop[j]) s+=a.odd(y)?-a.c:a.c; return s; }
    double energy(const Bits& y) const { double e=shift; for (auto& a:diag) e+=a.odd(y)?-a.c.real():a.c.real(); return e; }
    double hop_energy(int j,const Bits& y) const { double d=0; for (int k:touched[j]) d+=diag[k].odd(y)?2*diag[k].c.real():-2*diag[k].c.real(); return d; }
};
struct Model {
    int n=0; std::vector<Bits> perm; Ham h[2]; Bits all;
    std::vector<int> part; int parts=0;                     // connected pieces of H2
    std::vector<std::vector<int>> cycles[2];                // sets of generators multiplying to the identity
    std::vector<std::pair<int,int>> at;                     // sites of a hop on one or two spins, (-1,-1) otherwise
    void hop(Bits& y,int j) const { if (at[j].first<0) y^=perm[j]; else { y.flip(at[j].first); if (at[j].second>=0) y.flip(at[j].second); } }
    Model(const std::string& f1,const std::string& f2,bool local=true) {
        std::map<Bits,int> id; struct Raw { Bits x,z; cplx c; }; std::vector<Raw> raw[2];
        const std::string f[2]={f1,f2};
        for (int a=0;a<2;++a) {
            std::ifstream in(f[a]); if (!in) throw std::runtime_error("cannot read "+f[a]);
            std::string line;
            while (std::getline(in,line)) {
                std::istringstream s(line); double c; if (line.empty() || line[0]=='#') continue;
                if (!(s>>c)) continue;
                Raw r; r.c=c; int i; std::string p;
                while (s>>i>>p) {
                    if (i<1 || i>NMAX) throw std::runtime_error("site out of range, recompile with a larger NMAX");
                    n=std::max(n,i); --i; if (r.x[i]||r.z[i]) throw std::runtime_error("repeated site in a term");
                    if (p=="X"||p=="1") r.x.set(i); else if (p=="Z"||p=="3") r.z.set(i);
                    else if (p=="Y"||p=="2") { r.x.set(i); r.z.set(i); r.c*=cplx(0,1); } else throw std::runtime_error("unknown operator "+p);
                }
                if (r.x.any() && !id.count(r.x)) { id[r.x]=int(perm.size()); perm.push_back(r.x); }
                raw[a].push_back(r);
            }
        }
        for (int i=0;i<n;++i) all.set(i);
        std::vector<int> root(n); std::iota(root.begin(),root.end(),0);
        auto find=[&](int v) { while (root[v]!=v) v=root[v]=root[root[v]]; return v; };
        for (auto& p:perm) at.push_back(p.count()<=2?ends(p):std::make_pair(-1,-1));
        for (int a=0;a<2;++a) {
            Ham& H=h[a]; H.hop.resize(perm.size());
            auto make=[](const Raw& r) { Term t; t.z=r.z; t.c=r.c; if (r.z.any() && r.z.count()<=2) std::tie(t.i,t.k)=ends(r.z); return t; };
            auto add=[&](std::vector<Term>& v,const Raw& r) { for (auto& t:v) if (t.z==r.z) { t.c+=r.c; return; } v.push_back(make(r)); };
            std::map<Bits,int> have; std::vector<std::vector<int>> with(n);
            for (auto& r:raw[a]) {
                if (r.x.any()) add(H.hop[id[r.x]],r); else if (r.z.any()) { auto e=have.emplace(r.z,int(H.diag.size())); if (e.second) H.diag.push_back(make(r)); else H.diag[e.first->second].c+=r.c; } else H.shift+=r.c.real();
                if (a==1 && r.c!=0.) { Bits s=r.x|r.z; const int first=find(ends(s).first); for (int w=0;w<Bits::W;++w) for (uint64_t x=s.w[w];x;x&=x-1) root[find(64*w+__builtin_ctzll(x))]=first; }
            }
            for (int k=0;k<int(H.diag.size());++k) for (int w=0;w<Bits::W;++w) for (uint64_t x=H.diag[k].z.w[w];x;x&=x-1) with[64*w+__builtin_ctzll(x)].push_back(k);
            H.touched.resize(perm.size());
            for (int j=0;j<int(perm.size());++j) {
                std::vector<Term> v; for (auto& t:H.hop[j]) if (std::abs(t.c)>1e-14) v.push_back(t); H.hop[j]=v;
                if (!v.empty()) H.allowed.push_back(j);
                if (at[j].first>=0) { for (int i:{at[j].first,at[j].second}) if (i>=0) for (int k:with[i]) if (perm[j].odd(H.diag[k].z)) H.touched[j].push_back(k); }
                else for (int k=0;k<int(H.diag.size());++k) if (perm[j].odd(H.diag[k].z)) H.touched[j].push_back(k);
            }
            if (local) find_cycles(a);
        }
        part.assign(n,-1); std::map<int,int> lab;
        for (int i=0;i<n;++i) { int r=find(i); if (!lab.count(r)) lab[r]=parts++; part[i]=lab[r]; }
    }
private:
    // All cycles of length 3 and 4, then a basis of the null space modulo two for the rest.
    void find_cycles(int a) {
        const auto& g=h[a].allowed; std::map<Bits,std::vector<std::pair<int,int>>> pairs; auto& out=cycles[a];
        std::map<Bits,int> single; for (int j:g) single[perm[j]]=j;
        for (size_t i=0;i<g.size();++i) for (size_t j=i+1;j<g.size();++j) {
            Bits m=perm[g[i]]^perm[g[j]];
            if (m.count()>6) continue;
            auto s=single.find(m); if (s!=single.end() && s->second>g[j]) out.push_back({g[i],g[j],s->second});
            bool near=(perm[g[i]]&perm[g[j]]).any(); if (near) pairs[m].push_back({g[i],g[j]});
        }
        std::map<std::vector<int>,int> seen;
        for (auto& e:pairs) for (size_t i=0;i<e.second.size();++i) for (size_t j=i+1;j<e.second.size();++j) {
            auto p=e.second[i],q=e.second[j]; std::vector<int> c={p.first,p.second,q.first,q.second};
            std::sort(c.begin(),c.end()); if (std::unique(c.begin(),c.end())!=c.end()) continue;
            if (seen.emplace(c,1).second) out.push_back(c);
        }
        const int M=int(g.size()); std::vector<std::vector<char>> basis; std::vector<int> lead;    // span of the cycles found so far
        auto reduce=[&](std::vector<char>& v) { for (size_t b=0;b<basis.size();++b) if (v[lead[b]]) for (int i=0;i<M;++i) v[i]^=basis[b][i]; for (int i=0;i<M;++i) if (v[i]) return i; return -1; };
        std::map<int,int> pos; for (int i=0;i<M;++i) pos[g[i]]=i;
        for (auto& c:out) { std::vector<char> v(M); for (int j:c) v[pos[j]]=1; int l=reduce(v); if (l>=0) { basis.push_back(v); lead.push_back(l); } }
        std::vector<Bits> row; std::vector<std::vector<char>> comb; std::vector<int> piv;
        for (int i=0;i<M;++i) {
            Bits m=perm[g[i]]; std::vector<char> v(M); v[i]=1;
            for (size_t r=0;r<row.size();++r) if (m[piv[r]]) { m^=row[r]; for (int k=0;k<M;++k) v[k]^=comb[r][k]; }
            if (m.any()) { int p=0; while (!m[p]) ++p; row.push_back(m); comb.push_back(v); piv.push_back(p); }
            else { auto w=v; int l=reduce(w); if (l>=0) { basis.push_back(w); lead.push_back(l); std::vector<int> c; for (int k=0;k<M;++k) if (v[k]) c.push_back(g[k]); if (c.size()<=32) out.push_back(c); } }
        }
    }
};
}
