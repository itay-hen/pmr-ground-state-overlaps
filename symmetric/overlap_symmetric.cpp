// Overlap at the symmetric point Gamma=J, H=-sum(XX+YY), from a graph representation. Bond operator 1+XX+YY = P+K (P exchange, K pairing).
// Half worlds A1,A2 (intact) and B1,B2 (cut), each from the interface to the uniform trial state, length beta/2.
// Joins: overlap (A1B1,A2B2) and norm (A1A2,B1B2). Given the graph each join has weight 2^(clusters).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <array>
using namespace std; typedef unsigned long long u64;
struct Op{double t;int b;}; struct Rec{int in_i,in_j,out;}; // out: ids out, out+1
static vector<int> par; static vector<unsigned char> pa;
static int root(int x,int&q){int r=x,p=0;while(par[r]!=r){p^=pa[r];r=par[r];} q=p;
  while(par[x]!=r&&x!=r){int n=par[x],o=pa[x];par[x]=r;pa[x]=p;p^=o;x=n;} return r;}
static bool join(int a,int b,int rel){int p,q;a=root(a,p);b=root(b,q);if(a==b){if((p^q)!=rel){puts("frustrated");exit(1);}return false;}par[a]=b;pa[a]=p^q^rel;return true;}
int main(int c,char**v){
  int w=atoi(v[1]),h=atoi(v[2]);double T=atof(v[3])/2;bool quad=v[4][0]=='q';int warm=atoi(v[5]),n=atoi(v[6]);mt19937_64 g(atoi(v[7]));int K=atoi(v[8]);int k0=0,k1=K;if(getenv("WIN"))sscanf(getenv("WIN"),"%d,%d",&k0,&k1);
  uniform_real_distribution<double> U(0,1);int N=w*h,r=quad?4:2;vector<int> bi[2],bj[2],piece(N);
  for(int x=0;x<w;x++)for(int y=0;y<h;y++){int s=x*h+y;piece[s]=(x>=w/2)+(quad&&y>=h/2?2:0);
    auto add=[&](int t){bi[0].push_back(s);bj[0].push_back(t);};if(x+1<w)add(s+h);if(y+1<h)add(s+1);}
  for(size_t k=0;k<bi[0].size();k++)if(piece[bi[0][k]]==piece[bj[0][k]]){bi[1].push_back(bi[0][k]);bj[1].push_back(bj[0][k]);}
  vector<int> np(r);for(int s:piece)np[s]++;
  vector<double> lf(4*N+2);for(int i=1;i<4*N+2;i++)lf[i]=lf[i-1]+log(i);
  auto lb=[&](int t,int m){m=abs(m);return m>t||((t+m)&1)?-1e9:lf[t]-lf[(t+m)/2]-lf[(t-m)/2]-t*log(2.);};
  vector<Op> ops[4],nw[4];vector<Rec> rec[4];int base[4],nov=0;
  vector<unsigned char> st[4];for(int k=0;k<4;k++){st[k].resize(N);}
  for(int s=0;s<N;s++){st[0][s]=st[1][s]=st[2][s]=st[3][s]=g()&1;}double p0=0,p1=0;int J=0; // region index: the first J*N/K sites in ord are interchanged
  vector<int> ord(N),pos(N);for(int i=0;i<N;i++)ord[i]=i;stable_sort(ord.begin(),ord.end(),[&](int a,int b){return piece[a]<piece[b];});
  for(int i=0;i<N;i++)pos[ord[i]]=i*(long long)K/N;  // site interchanged in regions k>pos
  vector<double> eta(K+1),Y(K+1),YS(K+1);vector<int> C(K+1);vector<int> mt(4*N);vector<char> seen(4*N);vector<int> f0;long trips=0;bool given=c>9;if(given){FILE*f=fopen(v[9],"r");for(auto&e:eta)if(fscanf(f,"%lf",&e)!=1){puts("eta");exit(1);}fclose(f);}int lastend=0;
  vector<vector<int>> endid(4,vector<int>(N));vector<char> bit;double acc=0;
  int home=getenv("HOME_K")?atoi(getenv("HOME_K")):-1;for(int it=-warm;it<n;it++){if(home>=0){if(it<-warm/2){k0=max(0,home-1);k1=min(K,home+1);}else{k0=0;k1=K;}}
    par.clear();pa.clear();auto fresh=[&]{par.push_back(par.size());pa.push_back(0);return (int)par.size()-1;};
    for(int k=0;k<4;k++){int H=k/2;auto&s=st[k];base[k]=par.size();vector<int> cur(N);for(int i=0;i<N;i++)cur[i]=fresh();
      nw[k].clear();rec[k].clear();size_t o=0;double R=bi[H].size(),t=-log(1-U(g))/R;
      while(true){bool old=o<ops[k].size()&&ops[k][o].t<t;if(!old&&t>=T)break;
        Op q;bool P;int i,j;
        if(old){q=ops[k][o++];i=bi[H][q.b];j=bj[H][q.b];s[i]^=1;s[j]^=1;P=g()>>63;}
        else{q={t,min((int)(U(g)*R),(int)R-1)};t-=log(1-U(g))/R;i=bi[H][q.b];j=bj[H][q.b];P=s[i]==s[j];}
        int a=fresh(),b=fresh();rec[k].push_back({cur[i],cur[j],a});nw[k].push_back(q);
        if(P){join(cur[i],b,0);join(cur[j],a,0);}else{join(cur[i],cur[j],1);join(a,b,1);}
        cur[i]=a;cur[j]=b;}
      endid[k]=cur;}
    // two joins: count clusters by work on roots
    vector<int> sp;vector<unsigned char> sq;int cnt[2];double lP[2];vector<int> kp[2];vector<unsigned char> kq[2];
    int m=par.size();
    // the legs of each half world are matched among themselves or run to a free end
    f0.assign(m,-1);for(int k=0;k<4;k++)for(int s=0;s<N;s++){int q,x=root(base[k]+s,q),l=k*N+s;if(f0[x]<0){f0[x]=l;mt[l]=-1;}else{mt[l]=f0[x];mt[f0[x]]=l;}}
    for(int k=k0;k<=k1;k++){fill(seen.begin(),seen.end(),0);int cl=0;
      auto across=[&](int l){int w=l/N,s=l%N;static const int id[4]={1,0,3,2},sw[4]={3,2,1,0};return (pos[s]<k?sw[w]:id[w])*N+s;};
      auto walk=[&](int l){while(l>=0&&!seen[l]){seen[l]=1;int a=across(l);seen[a]=1;l=mt[a];}};
      for(int l=0;l<4*N;l++)if(mt[l]<0&&!seen[l]){cl++;walk(l);}
      for(int l=0;l<4*N;l++)if(!seen[l]){cl++;walk(l);}
      C[k]=cl;}
    {double mx=-1e300;for(auto&y:Y)y=0;for(int k=k0;k<=k1;k++){Y[k]=C[k]*log(2.)+eta[k];mx=max(mx,Y[k]);}double S=0;for(int k=k0;k<=k1;k++)S+=Y[k]=exp(Y[k]-mx);for(auto&y:Y)y/=S;
     double u=U(g);J=k0;while(J<k1&&(u-=Y[J])>0)J++;}
    for(int x=0;x<m;x++){int q;root(x,q);}
    sp=par;sq=pa;
    for(int e=0;e<2;e++){ if(e){par=sp;pa=sq;}
      cnt[e]=0;int a1=base[0],a2=base[1],b1=base[2],b2=base[3];
      for(int s=0;s<N;s++){if(e){cnt[e]-=join(a1+s,b2+s,0);cnt[e]-=join(a2+s,b1+s,0);}else{cnt[e]-=join(a1+s,a2+s,0);cnt[e]-=join(b1+s,b2+s,0);}}
      // charge constraints. overlap: pieces of B1 and of B2. norm: total of A1, pieces of B1
      static vector<int> first,fg;static vector<unsigned char> fp;first.assign(m,-1);int G=e?2*r:r+1;
      vector<int> thr(G,0);vector<array<int,3>> tb;
      auto grp=[&](int k,int s){return e?(k>=2?(k-2)*r+piece[s]:-1):(k==0?r:k==2?piece[s]:-1);};
      fg.resize(m);fp.resize(m);
      for(int k=0;k<4;k++)for(int s=0;s<N;s++){int q,x=root(endid[k][s],q),G1=grp(k,s);
        if(first[x]<0){first[x]=1;fg[x]=G1;fp[x]=q;}
        else{int G0=fg[x];first[x]=2;if(G0<0&&G1<0)continue;if(G0<0)thr[G1]++;else if(G1<0)thr[G0]++;
          else{int rel=(fp[x]^q)?-1:1;if(G0==G1){if(rel==1){puts("bad");exit(1);}}else tb.push_back({G0,G1,rel});}}}
      double S=0;const int M=16;vector<int> net(G);for(int a=0;a<M;a++){fill(net.begin(),net.end(),0);u64 bb=0;int nb=0;
        for(auto&t:tb){if(!nb){bb=g();nb=64;}int z=(bb&1)?1:-1;bb>>=1;nb--;net[t[0]]+=z;net[t[1]]+=z*t[2];}
        double l=0;for(int q=0;q<G;q++)l+=lb(thr[q],net[q]);if(l>-1e8)S+=exp(l);}
      lP[e]=S/M;kp[e]=par;kq[e]=pa;}
    if(!given&&it<0&&it<-warm/5){double c=(k1-k0+1)*2./(20+(it+warm)*.5);c=min(c,1.*(k1-k0+1)/10);for(int k=0;k<=K;k++)if(k>=k0&&k<=k1)eta[k]-=c*(Y[k]-1./(k1-k0+1));}
    if(it>=0){if(getenv("WIN")){for(int k=0;k<=K;k++)YS[k]+=Y[k];p0+=Y[0]*lP[0];p1+=Y[K]*lP[1];}else{for(int k=0;k<=K;k++)YS[k]+=Y[k];if(J==0&&lastend==K)trips++;if(J==0||J==K)lastend=J;
      printf("%.8g %.8g %.8g %.8g\n",Y[K],Y[0],Y[K]*lP[1],Y[0]*lP[0]);}}
    if(it==0)fprintf(stderr,"eta %.10g ops %d\n",eta[K]-eta[0],m/2);
    {par=sp;pa=sq;int B[4]={base[0],base[1],base[2],base[3]};for(int s=0;s<N;s++){bool x=pos[s]<J;join(B[0]+s,x?B[3]+s:B[1]+s,0);join(B[2]+s,x?B[1]+s:B[3]+s,0);}}
    bit.assign(m,0);for(int x=0;x<m;x++)if(par[x]==x)bit[x]=g()>>63;
    auto sv=[&](int x){int q;int y=root(x,q);return bit[y]^q;};
    for(int k=0;k<4;k++){for(int s=0;s<N;s++)st[k][s]=sv(base[k]+s);ops[k].clear();
      for(size_t o=0;o<rec[k].size();o++)if(sv(rec[k][o].in_i)!=sv(rec[k][o].out))ops[k].push_back(nw[k][o]);}
  }
  fprintf(stderr,"trips %ld shares",trips);for(double y:YS)fprintf(stderr," %.3f",y/n);fputs("\neta",stderr);for(double e:eta)fprintf(stderr," %.6f",e-eta[0]);fputs("\n",stderr);if(getenv("WIN")){printf("%d %d %.8g %.8g",k0,k1,k0==0?p0/YS[0]:1.,k1==K?p1/YS[K]:1.);for(int k=k0;k<=k1;k++)printf(" %.8g",log(YS[k])-eta[k]);puts("");}else printf("# %.12g\n",eta[K]-eta[0]);}
