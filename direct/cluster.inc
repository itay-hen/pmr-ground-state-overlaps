// Cluster update, included inside class Sampler. It applies when D_0 has only one- and two-spin Z terms, and every hop is
// X_i or X_i X_j with a constant positive weight. Couplings may have either sign.
// Event times are drawn from their conditional law. Every vertex is then replaced by relations between the spins around it.
// For a bond with coupling J, hop weight G, C=max(|J|,G), and "favourable" meaning Z_i Z_j=-sign(J):
//   relation                              weight            allows
//   equal-time pairs favourable           h=G/2+min(|J|,G)/2      no hop and hop, favourable pairs
//   lines cross, favourable               c=h                     no hop favourable, hop unfavourable
//   equal-time pairs unfavourable         h'=G-h                  no hop and hop, unfavourable pairs
//   lines cross, unfavourable             c'=h'                   no hop unfavourable, hop favourable
//   all four spins locked, favourable     f=|J|+C-2h              no hop favourable
// The sums reproduce the matrix elements C+|J|, C-|J| (no hop) and G (hop). X_i cuts a line, Z_i ties a spin to a fixed one.
// All spin assignments obeying the relations have equal weight, so Z_R for a given graph is proportional to their number.
    struct Bond { int a,b,hop; double J,h,k,f; int s; };       // b=-1: field term
    struct Vertex { int hop,n0,p0,n1,p1; };
    std::vector<int> up,parity,color;
    int node() { up.push_back(-1); parity.push_back(0); return int(up.size())-1; }
    std::pair<int,int> root(int v) {                          // root and relative sign
        int r=v,p=0; while (up[r]>=0) { p^=parity[r]; r=up[r]; }
        for (int q=p;up[v]>=0 && up[v]!=r;) { const int next=up[v],e=parity[v]; up[v]=r; parity[v]=q; q^=e; v=next; }
        return {r,p};
    }
    bool relate(int a,int b,int p) {                          // value(a)^value(b)=p, false if this contradicts earlier relations
        auto x=root(a),y=root(b); p^=x.second^y.second; if (x.first==y.first) return !p;
        if (up[x.first]>up[y.first]) std::swap(x,y); up[x.first]+=up[y.first]; up[y.first]=x.first; parity[y.first]=p; ++merges; return true;
    }
    long merges=0;
    void make_clusters() {
        std::string why; for (int a=0;a<2;++a) { for (auto& d:M.h[a].diag) if (d.z.count()>2) why="a diagonal term acts on more than two spins"; for (int j:M.h[a].allowed) { if (M.perm[j].count()>2) why="a hop flips more than two spins"; if (M.h[a].hop[j].size()!=1 || M.h[a].hop[j][0].z.any()) why="a hop depends on the state"; else if (M.h[a].hop[j][0].c.real()>=0) why="a hop has a negative weight"; } }
        if (!why.empty()) throw std::runtime_error("cluster update not available: "+why);
        make_terms(0); make_terms(1);
    }
    struct Terms { std::vector<Bond> b; std::vector<double> cum; std::vector<int> of; double total=0; };
    Terms terms[2];
    void make_terms(int a) {
        const Ham& H=M.h[a]; Terms& T=terms[a]; T.of.assign(M.perm.size(),-1); std::map<Bits,std::pair<double,int>> m;
        for (auto& d:H.diag) { auto e=m.emplace(d.z,std::make_pair(0.,-1)).first; e->second.first+=d.c.real(); }
        for (int j:H.allowed) { if (M.perm[j].count()==1) continue; m.emplace(M.perm[j],std::make_pair(0.,-1)).first->second.second=j; }
        auto put=[&](Bond b,double r) { if (r<=0) return; if (b.hop>=0) T.of[b.hop]=int(T.b.size()); T.b.push_back(b); T.cum.push_back(T.total+=r); };
        for (auto& e:m) {
            const auto [i,k]=ends(e.first);
            const double J=e.second.first,G=e.second.second<0?0:std::abs(H.hop[e.second.second][0].c),A=std::abs(J);
            if (k<0) { put({i,-1,-1,A,0,0,2*A,J>0},2*A); continue; }
            const double C=std::max(A,G),h=(G+std::min(A,G))/2; put({i,k,e.second.second,A,h,G-h,A+C-2*h,J>0},C+A);
        }
        for (int j:H.allowed) if (M.perm[j].count()==1) { const int i=M.at[j].first; const double G=std::abs(H.hop[j][0].c); put({i,-1,j,0,G,0,0,0},G); }
    }
    void cluster() {
        std::array<std::vector<Event>,4> ev; for (int h=0;h<4;++h) draw_times(h,ev[h]);
        up.clear(); parity.clear(); merges=0; const int ghost=node(),n=M.n; int base[4]; std::array<std::vector<Vertex>,4> vert;
        static thread_local std::vector<int> cur,sg;
        for (int h=0;h<4;++h) {
            const int a=h&1; const Terms& T=terms[a]; Bits y=begin(h,s,regions[current]); base[h]=int(up.size()); cur.resize(n); sg.assign(n,0); for (int i=0;i<n;++i) cur[i]=node();
            auto gap=[&] { return T.total>0?exponential()/T.total:INFINITY; };
            double now=gap(); size_t e=0;
            while (e<ev[h].size() || now<t) {
                const bool flip=e<ev[h].size() && ev[h][e].u<=now; int id;
                if (flip) { id=T.of[ev[h][e++].j]; }
                else { now+=gap(); id=int(std::lower_bound(T.cum.begin(),T.cum.end(),unit()*T.total)-T.cum.begin()); id=std::min(id,int(T.b.size())-1); }
                const Bond& b=T.b[id];
                if (b.b<0) {
                    if (b.hop<0) { if (y[b.a]==b.s) relate(cur[b.a],ghost,b.s^sg[b.a]); continue; }
                    Vertex v{b.hop,cur[b.a],sg[b.a],0,0}; v.n1=cur[b.a]=node(); sg[b.a]=0; vert[h].push_back(v); if (flip) y.flip(b.a); continue;
                }
                const bool good=(y[b.a]^y[b.b])==b.s; int kind;     // 0 h, 1 c, 2 h', 3 c', 4 f
                if (flip) kind=unit()*(b.h+b.k)<b.h?(good?0:1):(good?3:2);
                else { double x=unit()*(b.J+std::max(b.J,b.h+b.k)); if (good) kind=x<b.h?0:x<2*b.h?1:4; else { if (x>=2*b.k) continue; kind=x<b.k?2:3; } }
                Vertex v{b.hop,cur[b.a],sg[b.a],0,0}; const int p=kind==2||kind==3?1-b.s:b.s;
                if (kind==1||kind==3) { std::swap(cur[b.a],cur[b.b]); std::swap(sg[b.a],sg[b.b]); sg[b.a]^=p; sg[b.b]^=p; }
                else {
                    relate(cur[b.a],cur[b.b],p^sg[b.a]^sg[b.b]); if (kind==4) continue;
                    cur[b.a]=cur[b.b]=node(); sg[b.a]=0; sg[b.b]=p;
                }
                v.n1=cur[b.a]; v.p1=sg[b.a]; vert[h].push_back(v); if (flip) M.hop(y,b.hop);
            }
        }
        // Number of assignments for every region, from the lines that end at the interface.
        const int K=int(regions.size()); std::vector<std::pair<int,int>> end(4*n+1); std::unordered_map<int,int> id; std::vector<int> up0,par0; up0.swap(up); par0.swap(parity);
        auto full=[&](int v) { int p=0; while (up0[v]>=0) { if (const int g=up0[v];up0[g]>=0) { par0[v]^=par0[g]; up0[v]=up0[g]; } p^=par0[v]; v=up0[v]; } return std::make_pair(v,p); };
        for (int h=0;h<4;++h) for (int i=0;i<n;++i) { auto r=full(base[h]+i); end[h*n+i]={id.emplace(r.first,int(id.size())).first->second,r.second}; }
        const int m=int(id.size()); share.assign(K,0.); signed_share.resize(K); double top=-INFINITY;
        auto join=[&](const Bits& R) { up.assign(m,-1); parity.assign(m,0); merges=0; for (int h=0;h<2;++h) for (int i=0;i<n;++i) { auto x=end[h*n+i],y=end[(R[i]?3-h:2+h)*n+i]; if (!relate(x.first,y.first,x.second^y.second)) return false; } return true; };
        for (int k=0;k<K;++k) { share[k]=join(regions[k])?eta[k]-merges*M_LN2:-INFINITY; top=std::max(top,share[k]); }
        double z=0; for (auto& y:share) { y=std::isfinite(y)?std::exp(y-top):0.; z+=y; }
        for (int k=0;k<K;++k) { share[k]/=z; signed_share[k]=share[k]; }
        double x=unit(); int c=0; for (int k=0;k<K;++k) { if (share[k]<=0) continue; c=k; if ((x-=share[k])<0) break; }
        current=c; join(regions[c]);
        // Colours: first the joined roots, then every node through its root.
        std::vector<int> tint(m); for (int v=0;v<m;++v) if (up[v]<0) tint[v]=int(rng()>>63);
        std::vector<int> value(m); for (int v=0;v<m;++v) { auto r=root(v); value[v]=tint[r.first]^r.second; }
        up.swap(up0); parity.swap(par0); color.assign(up.size(),0);
        const auto g=root(ghost); for (int v=0;v<int(up.size());++v) if (up[v]<0) { auto it=id.find(v); color[v]=it==id.end()?int(rng()>>63):value[it->second]; }
        if (color[g.first]!=g.second) {                       // the fixed spin has value zero: turn over its whole component
            auto it=id.find(g.first); if (it==id.end()) color[g.first]^=1;
            else { std::swap(up,up0); std::swap(parity,par0); const int r=root(it->second).first; std::vector<char> in(m); for (int v=0;v<m;++v) in[v]=root(v).first==r; std::swap(up,up0); std::swap(parity,par0); for (auto& e:id) if (in[e.second]) color[e.first]^=1; }
        }
        auto val=[&](int v,int p) { auto r=root(v); return color[r.first]^r.second^p; };
        for (int l=0;l<2;++l) for (int i=0;i<n;++i) if (s[l][i]!=val(base[l]+i,0)) s[l].flip(i);
        for (int h=0;h<4;++h) { op[h].clear(); for (auto& v:vert[h]) if (val(v.n0,v.p0)!=val(v.n1,v.p1)) op[h].push_back(v.hop); }
        if (opt.moves || opt.blocks) for (int h=0;h<4;++h) w[h]=weight(h&1,begin(h,s,regions[current]),op[h]);
    }
