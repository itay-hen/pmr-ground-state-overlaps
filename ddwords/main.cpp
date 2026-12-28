#include "word.hpp"
#include <charconv>
#include <chrono>
#include <iostream>
#include <iomanip>
#include <string>
using namespace ddwords;

template<class T> T parse(std::string s) {
    T x;
    auto [p,e]=std::from_chars(s.data(),s.data()+s.size(),x);
    if (e!=std::errc() || p!=s.data()+s.size()) throw std::invalid_argument("invalid argument");
    return x;
}
int main(int argc,char** argv) try {
    if (argc!=11) throw std::invalid_argument("W H beta beta gamma quadrants|vertical burn records init seed");
    int w=parse<int>(argv[1]), h=parse<int>(argv[2]);
    double t=.5*parse<double>(argv[3]), gamma=parse<double>(argv[5]);
    std::string mode=argv[6];
    int burn=parse<int>(argv[7]), records=parse<int>(argv[8]), init=parse<int>(argv[9]);
    RNG rng(parse<std::uint64_t>(argv[10]));
    if (!(w>=2 && h>=1 && 1LL*w*h<=100000 && t>0 && t<=1000 && t==.5*parse<double>(argv[4])
          && gamma>0 && gamma<=1 && (mode=="quadrants" || mode=="vertical") &&
          (h>1 || mode=="vertical") && burn>=0 && records>0 && init>=0 && init<6))
        throw std::invalid_argument("bad parameters");
    Grid grid(w,h,mode=="quadrants");
    State old,next;
    int crossed=init/3;
    Vec z(2*grid.n);
    for (int i=0;i<grid.n;++i)
        z[i+grid.n]=z[i]=init%3==0?int(rng()>>63):init%3==1?0:(grid.part[i]==1 || grid.part[i]==2);
    for (auto& word:old) { word.initial=z; word.evaluate(grid,t); }
    Move move;
    auto start=std::chrono::steady_clock::now();
    std::cout << std::setprecision(16) << "crossed,trial,accept,prob,q_l,q_r,n_l,n_r\n";
    long long first_accept=-1;
    for (long long it=-1LL*burn;it<records;++it) {
        auto [trial,accept,a]=move.sweep(grid,old,next,crossed,t,gamma,rng);
        if (accept && first_accept<0) first_accept=it+burn;
        if (it>=0) std::cout<<crossed<<','<<trial<<','<<accept<<','<<a<<','
            <<old[0].tags.size()<<','<<old[1].tags.size()<<','
            <<move.side[0].list.size()<<','<<move.side[1].list.size()<<'\n';
    }
    std::cerr<<"elapsed "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<'\n';
    std::cerr<<"first_accept "<<first_accept<<'\n';
    if (!std::cout.flush()) throw std::runtime_error("write error");
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
