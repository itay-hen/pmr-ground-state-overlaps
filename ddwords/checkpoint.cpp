// Restartable front end for the same sampler as main.cpp.
// Save only a physical state and the RNG. Reconstruct divided differences
// deterministically from the two words. No auxiliary graph survives a step.
#include "word.hpp"
#include <chrono>
#include <charconv>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <filesystem>
using namespace ddwords;
namespace fs=std::filesystem;
using Clock=std::chrono::steady_clock;
template<class T> T parse(std::string s) {
    T x;
    auto [p,e]=std::from_chars(s.data(),s.data()+s.size(),x);
    if (e!=std::errc() || p!=s.data()+s.size()) throw std::invalid_argument("invalid parameter");
    return x;
}
void savevec(std::ofstream& out, const Vec& v) {
    std::size_t n=v.size();
    out.write(reinterpret_cast<const char*>(&n),sizeof n);
    out.write(reinterpret_cast<const char*>(v.data()),n*sizeof(int));
}
void readvec(std::ifstream& in,Vec& v) {
    std::size_t n=0;
    in.read(reinterpret_cast<char*>(&n),sizeof n);
    if (!in || n>50000000) throw std::runtime_error("bad checkpoint size");
    v.resize(n);
    in.read(reinterpret_cast<char*>(v.data()),n*sizeof(int));
    if (!in) throw std::runtime_error("incomplete checkpoint");
}
int main(int argc,char** argv) try {
    if (argc<12||argc>13) throw std::invalid_argument("W H beta beta gamma quadrants|vertical burn records init seed prefix [budget]");
    int w=parse<int>(argv[1]),h=parse<int>(argv[2]);
    double t=.5*parse<double>(argv[3]),gamma=parse<double>(argv[5]);
    std::string mode=argv[6];
    int burn=parse<int>(argv[7]), records=parse<int>(argv[8]),init=parse<int>(argv[9]);
    RNG rng(parse<std::uint64_t>(argv[10]));
    if (!(w>=2 && h>=1 && 1LL*w*h<=100000 && t>0 && t<=1000 && t==.5*parse<double>(argv[4])
          && gamma>0 && gamma<=1 && (mode=="quadrants" || mode=="vertical") &&
          (h>1 || mode=="vertical") && burn>=0 && records>0 && init>=0 && init<6))
        throw std::invalid_argument("bad parameters");
    int budget=argc==13?parse<int>(argv[12]):burn+records;
    if(budget<=0)throw std::invalid_argument("nonpositive budget");
    std::string prefix=argv[11], signature="GS-D1";
    for(int i=1;i<=10;++i) signature+=" "+std::string(argv[i]);
    const std::string ck=prefix+".state",trace=prefix+".partial";
    if(fs::exists(prefix+".csv")) throw std::logic_error("stream complete");
    Grid grid(w,h,mode=="quadrants");
    State old,next;
    int crossed=init/3;
    long long step=0,first=-1,offset=0;
    double prior=0;
    if(fs::exists(ck)) {
        std::ifstream src(ck,std::ios::binary);
        std::string sig;std::getline(src,sig);
        if(sig!=signature)throw std::runtime_error("checkpoint parameters");
        src>>step>>first>>crossed>>offset>>prior>>rng;
        if(!src||src.get()!='\n'||step<0||step>burn+records||offset<0||(crossed!=0&&crossed!=1))
            throw std::runtime_error("checkpoint metadata");
        for(auto& word:old){
            readvec(src,word.initial);readvec(src,word.tags);
            if(word.initial.size()!=2*grid.n)throw std::runtime_error("checkpoint lattice");
            for(auto v:word.initial)if(v!=0&&v!=1)throw std::runtime_error("checkpoint spin");
            for(auto u:word.tags)if(u<0||u/2>=int(grid.edges.size())||((u&1)&&grid.edges[u/2].cut))
                throw std::runtime_error("checkpoint permutation");
            word.evaluate(grid,t);
        }
        if(fs::file_size(trace)<std::uintmax_t(offset))throw std::runtime_error("short trace");
        fs::resize_file(trace,offset);
    }else{
        Vec z(2*grid.n);
        for(int i=0;i<grid.n;++i)
            z[i+grid.n]=z[i]=init%3==0?int(rng()>>63):init%3==1?0:(grid.part[i]==1||grid.part[i]==2);
        for(auto& word:old){ word.initial=z;word.evaluate(grid,t); }
        if(fs::exists(trace) && fs::file_size(trace)>100)throw std::logic_error("trace without checkpoint");
    }
    std::ofstream out(trace,std::ios::binary|std::ios::app);
    out<<std::setprecision(16);
    if(!offset && !fs::file_size(trace))out<<"crossed,trial,accept,prob,q_l,q_r,n_l,n_r\n";
    Move move;
    auto start=Clock::now();
    auto elapsed=[&](){return prior+std::chrono::duration<double>(Clock::now()-start).count();};
    const long long stop=std::min<long long>(step+budget,burn+records);
    while(step<stop) {
        auto [trial,accept,a]=move.sweep(grid,old,next,crossed,t,gamma,rng);
        if(accept && first<0)first=step;
        if(step>=burn)out<<crossed<<','<<trial<<','<<accept<<','<<a<<','
            <<old[0].tags.size()<<','<<old[1].tags.size()<<','
            <<move.side[0].list.size()<<','<<move.side[1].list.size()<<'\n';
        ++step;
        if(step%128==0||step==stop){
            out.flush();
            offset=out.tellp();
            if(!out||offset<=0)throw std::runtime_error("trace write error");
            std::ofstream dest(ck+".new",std::ios::binary);
            dest<<signature<<'\n'<<step<<' '<<first<<' '<<crossed<<' '<<offset<<' '
                <<std::setprecision(17)<<elapsed()<<' '<<rng<<'\n';
            for(auto& word:old){savevec(dest,word.initial);savevec(dest,word.tags);}
            dest.close(); if(!dest)throw std::runtime_error("checkpoint write error");
            fs::rename(ck+".new",ck);
        }
    }
    out.close();
    if(step==burn+records) {
        std::ofstream notes(prefix+".log.new");
        notes<<"elapsed "<<elapsed()<<"\nfirst_accept "<<first<<'\n';
        notes.close();
        if(!notes)throw std::runtime_error("log write error");
        fs::rename(prefix+".log.new",prefix+".log");
        fs::rename(trace,prefix+".csv");
    }
} catch(const std::exception& e){ std::cerr<<e.what()<<'\n';return 1; }
