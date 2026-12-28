// Block heat bath, included inside class Sampler. Event times are drawn from their exact conditional law, the complete
// history of a small block of spins is redrawn along a path given all others, and the times are discarded.
// A block inside or outside R sees one path with free ends: a left sequence, the interface and the connected right sequence.
    struct Event { double u; int j; };                       // u: distance from the interface
    struct Block {
        std::vector<int> site; Bits mask; int d; std::vector<Bits> state;
        std::vector<int> diag[2],kind[2],env[2];              // kind: 0 inside, -1 unaffected, k>0 class; env: changes the local matrix
        std::vector<std::vector<int>> cls[2];
    };
    struct Edge { int a,b,j; double w; };
    struct Grid { double u; int seg,first,last; };
    std::vector<Block> blocks;
    void make_blocks() {
        std::map<Bits,int> seen;
        for (auto& p:M.perm) if (p.count()<=3 && seen.emplace(p,1).second) {
            Block b; b.mask=p; for (int i=0;i<M.n;++i) if (p[i]) b.site.push_back(i);
            b.d=1<<b.site.size(); for (int x=0;x<b.d;++x) { Bits y; for (size_t i=0;i<b.site.size();++i) if (x>>i&1) y.set(b.site[i]); b.state.push_back(y); }
            for (int a=0;a<2;++a) {
                const Ham& H=M.h[a]; Bits around; std::map<Bits,std::vector<int>> c;
                for (int k=0;k<int(H.diag.size());++k) if ((H.diag[k].z&p).any()) { b.diag[a].push_back(k); around=around|H.diag[k].z; }
                b.kind[a].assign(M.perm.size(),-1); b.env[a].assign(M.perm.size(),0); b.cls[a].emplace_back();
                for (int j:H.allowed) c[M.perm[j].minus(p)].push_back(j);
                for (auto& e:c) {
                    bool touch=e.second.size()>1; for (int j:e.second) { if ((M.perm[j]&p).any()) touch=true; for (auto& f:H.hop[j]) if ((f.z&p).any()) touch=true; }
                    if (!e.first.any()) { b.cls[a][0]=e.second; for (int j:e.second) { b.kind[a][j]=0; for (auto& f:H.hop[j]) around=around|f.z; } }
                    else if (touch) { for (int j:e.second) b.kind[a][j]=int(b.cls[a].size()); b.cls[a].push_back(e.second); }
                }
                for (int j:H.allowed) b.env[a][j]=(M.perm[j].minus(p)&around).any();
            }
            blocks.push_back(b);
        }
    }
    double exponential() { return -std::log(unit()); }
    void draw_times(int h,std::vector<Event>& e) {            // density exp(sum_i x_i dt_i) on the simplex sum_i dt_i = t
        const Ham& H=M.h[h&1]; const Ops& o=op[h]; const int n=int(o.size())+1; e.clear(); if (n==1) return;
        static thread_local std::vector<double> x,dt; x.resize(n); dt.resize(n); Bits y=begin(h,s,regions[current]); x[0]=-H.energy(y);
        for (int i=1;i<n;++i) { x[i]=x[i-1]-H.hop_energy(o[i-1],y); M.hop(y,o[i-1]); }
        const int m=int(std::max_element(x.begin(),x.end())-x.begin()); double L=x[m]+n/t,lo=x[m];
        for (int k=0;k<100;++k) { double f=0,g=0; for (double v:x) { double z=1/(L-v); f+=z; g+=z*z; } double next=L-(1/f-1/t)*f*f/g; if (!(next>lo)) next=.5*(L+lo); if (std::abs(next-L)<1e-9*(L-lo)) break; L=next; }
        for (;;) { double left=t; for (int i=0;i<n && left>0;++i) if (i!=m) left-=dt[i]=exponential()/(L-x[i]); if (left>0 && exponential()>=(L-x[m])*left) { dt[m]=left; break; } }
        double u=0; for (int i=0;i<n-1;++i) e.push_back({u+=dt[i],o[i]});
    }
    void heat_bath(int draws) {
        std::array<std::vector<Event>,4> ev; for (int h=0;h<4;++h) draw_times(h,ev[h]);
        for (int k=0;k<draws;++k) redraw(blocks[pick(int(blocks.size()))],pick(2),ev);
        for (int h=0;h<4;++h) { op[h].clear(); for (auto& e:ev[h]) op[h].push_back(e.j); w[h]=weight(h&1,begin(h,s,regions[current]),op[h]); }
    }
    void redraw(const Block& b,int l,std::array<std::vector<Event>,4>& ev) {
        const int r=partner(b.mask,l); if (r<0) return;
        static thread_local std::vector<Edge> edge; static thread_local std::vector<Grid> grid; static thread_local std::vector<double> f; std::vector<Event> keep[2];
        edge.clear(); grid.clear(); const int d=b.d; int seam=0; Bits y=s[l]; for (auto& e:ev[l]) y^=M.perm[e.j];
        for (int seg=0;seg<2;++seg) {                          // from the free end on the left to the free end on the right
            const int h=seg?r:l,a=h&1; const Ham& H=M.h[a]; const auto& E=ev[h]; const int m=int(E.size());
            if (seg) { y=begin(r,s,regions[current]); seam=int(grid.size()); }
            int first=0,last=0; std::array<double,8> rate{}; bool stale=true; double now=0;
            auto code=[&](const Bits& z) { int x=0; for (size_t i=0;i<b.site.size();++i) x|=int(z[b.site[i]])<<i; return x; };
            auto edges=[&](int kind,bool inner) {
                const int f0=int(edge.size()); const Bits out=y.minus(b.mask);
                for (int x=0;x<d;++x) { const Bits z=out|b.state[x]; for (int j:b.cls[a][kind]) { const double v=std::abs(H.amp(j,z)); if (v>1e-14) edge.push_back({x,x^code(M.perm[j]),j,v}); } if (inner) edge.push_back({x,x,-1,rate[x]}); }
                return f0;
            };
            for (int i=0;i<=m;++i) {
                const double stop=i==m?t:(seg?E[i].u:t-E[m-1-i].u);
                if (stale) {
                    const Bits out=y.minus(b.mask); double lo=INFINITY; for (int x=0;x<d;++x) { double e=0; const Bits z=out|b.state[x]; for (int k:b.diag[a]) e+=z.odd(H.diag[k].z)?-H.diag[k].c.real():H.diag[k].c.real(); rate[x]=-e; lo=std::min(lo,-e); }
                    for (int x=0;x<d;++x) rate[x]+=1-lo;
                    first=edges(0,true); last=int(edge.size()); stale=false;
                }
                for (const double v=rate[code(y)];;) { now+=exponential()/v; if (now>=stop) break; grid.push_back({now,seg,first,last}); }
                now=stop; if (i==m) break;
                const int j=seg?E[i].j:E[m-1-i].j,kind=b.kind[a][j];
                if (kind<0) keep[seg].push_back({stop,j});
                else if (kind==0) grid.push_back({stop,seg,first,last});
                else { const int f0=edges(kind,false); grid.push_back({stop,seg,f0,int(edge.size())}); }
                y^=M.perm[j]; if (b.env[a][j]) stale=true;
            }
        }
        const int n=int(grid.size()); f.assign((n+1)*d,0.); for (int x=0;x<d;++x) f[x]=1;
        for (int k=0;k<n;++k) { double *in=&f[k*d],*out=in+d,top=0; for (int e=grid[k].first;e<grid[k].last;++e) out[edge[e].b]+=in[edge[e].a]*edge[e].w; for (int x=0;x<d;++x) top=std::max(top,out[x]); if (!(top>0)) throw std::runtime_error("heat bath: no path"); for (int x=0;x<d;++x) out[x]/=top; }
        auto draw=[&](auto weight_of,int lo,int hi) { double z=0; for (int i=lo;i<hi;++i) z+=weight_of(i); double x=unit()*z; int c=-1; for (int i=lo;i<hi;++i) { const double v=weight_of(i); if (v<=0) continue; c=i; if ((x-=v)<0) break; } return c; };
        int x=draw([&](int i) { return f[n*d+i]; },0,d); std::vector<Event> made[2]; int mid=x;
        for (int k=n-1;k>=0;--k) {
            const int e=draw([&](int i) { return edge[i].b==x?f[k*d+edge[i].a]*edge[i].w:0.; },grid[k].first,grid[k].last);
            if (edge[e].j>=0) made[grid[k].seg].push_back({grid[k].u,edge[e].j});
            x=edge[e].a; if (k==seam) mid=x;
        }
        s[l]=s[l].minus(b.mask)|b.state[mid];
        for (int seg=0;seg<2;++seg) {
            std::reverse(made[seg].begin(),made[seg].end()); auto& E=ev[seg?r:l]; E.clear();
            std::merge(keep[seg].begin(),keep[seg].end(),made[seg].begin(),made[seg].end(),std::back_inserter(E),[](const Event& p,const Event& q) { return p.u<q.u; });
            if (!seg) { std::reverse(E.begin(),E.end()); for (auto& e:E) e.u=t-e.u; }
        }
    }
