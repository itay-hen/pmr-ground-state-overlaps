// Direct estimation of the ground-state overlap of two Hamiltonians. See README.md in this directory.
#include "sampler.hpp"
#include <atomic>
#include <cstdio>
#include <iostream>
#include <mutex>
#include <thread>
using namespace direct;
int main(int argc,char** argv) try {
    std::vector<std::string> file; Options o; long warm=2000,sweeps=10000; int runs=1,threads=1,bins=32; bool nobias=false; uint64_t seed=1; std::string out,ckpt,resume;
    for (int i=1;i<argc;++i) {
        std::string a=argv[i]; auto val=[&]() -> std::string { if (++i>=argc) throw std::runtime_error("missing value after "+a); return argv[i]; };
        if (a=="--beta") o.beta=std::stod(val()); else if (a=="--warm") warm=std::stol(val()); else if (a=="--sweeps") sweeps=std::stol(val());
        else if (a=="--runs") runs=std::stoi(val()); else if (a=="--threads") threads=std::stoi(val()); else if (a=="--seed") seed=std::stoull(val());
        else if (a=="--local") o.local=std::stoi(val()); else if (a=="--block") o.block=std::stod(val()); else if (a=="--no-block") o.blocks=false; else if (a=="--no-moves") o.moves=false;
        else if (a=="--regions") o.regions=std::stoi(val()); else if (a=="--cluster") { o.cluster=true; o.moves=o.blocks=false; } else if (a=="--cluster-and-local") o.cluster=true; else if (a=="--pair") o.pair=true; else if (a=="--no-bias") nobias=true; else if (a=="--pieces") o.pieces=true; else if (a=="--no-slide") o.slide=false; else if (a=="--out") out=val();
        else if (a=="--checkpoint") ckpt=val(); else if (a=="--resume") resume=val();
        else if (a[0]=='-') throw std::runtime_error("unknown option "+a); else file.push_back(a);
    }
    if (file.size()!=2) throw std::runtime_error("usage: overlap_direct H1.txt H2.txt --beta 8 --warm 2000 --sweeps 10000 --runs 12 --threads 4 --seed 1 [--out runs.jsonl]");
    if (sweeps<bins) throw std::runtime_error("too few sweeps");
    const Model M(file[0],file[1],o.moves); std::mutex lock; std::atomic<int> next{0}; std::string error;
    FILE* f=out.empty()?stdout:std::fopen(out.c_str(),"w"); if (!f) throw std::runtime_error("cannot write "+out);
    auto work=[&] { for (int r;(r=next++)<runs;) try {
        const uint64_t id=seed+103*uint64_t(r); Sampler S(M,o,id); const int K=int(S.regions.size());
        if (!resume.empty()) { std::ifstream in(resume+"."+std::to_string(id)); if (!in) throw std::runtime_error("no checkpoint for seed "+std::to_string(id)); S.load(in); }
        else for (long n=1;n<=warm;++n) {                      // biases are adapted in the first four fifths, then frozen; with --no-bias they stay equal
            S.sweep(); if (5*n>4*warm || nobias) continue;
            const double g=1/(n+20.+K); for (int k=0;k<K;++k) S.eta[k]-=g*(K*S.share[k]-1);
        }
        std::fill(S.tried,S.tried+Sampler::NMOVE,0); std::fill(S.taken,S.taken+Sampler::NMOVE,0);
        std::vector<std::vector<double>> bin(bins,std::vector<double>(K)); std::vector<double> imag(K); std::vector<long> count(bins); double q=0,phase=0; long trips=0; int last=-1;
        
        for (long n=0;n<sweeps;++n) {
            S.sweep(); const int b=int(n*bins/sweeps); ++count[b]; for (int k=0;k<K;++k) { bin[b][k]+=S.signed_share[k].real(); imag[k]+=S.signed_share[k].imag(); phase+=S.signed_share[k].real(); }
            q+=S.length()/4.; if (S.current==0) { trips+=last==1; last=0; } if (S.current==K-1) last=1;
        }
        if (!ckpt.empty()) { std::ofstream c(ckpt+"."+std::to_string(id)); S.save(c); }
        std::lock_guard<std::mutex> g(lock); std::fprintf(f,"{\"seed\":%llu,\"beta\":%.17g,\"warm\":%ld,\"sweeps\":%ld,\"q\":%.6g,\"trips\":%ld,\"mean_phase\":%.6g",(unsigned long long)id,o.beta,warm,sweeps,q/sweeps,trips,phase/sweeps);
        std::fprintf(f,",\"region_size\":["); for (int k=0;k<K;++k) std::fprintf(f,"%s%d",k?",":"",S.regions[k].count());
        std::fprintf(f,"],\"eta\":["); for (int k=0;k<K;++k) std::fprintf(f,"%s%.12g",k?",":"",S.eta[k]);
        std::fprintf(f,"],\"moves\":{"); for (int k=0;k<Sampler::NMOVE;++k) std::fprintf(f,"%s\"%s\":[%ld,%ld]",k?",":"",Sampler::name(k),S.taken[k],S.tried[k]);
        std::fprintf(f,"},\"bins\":["); for (int b=0;b<bins;++b) { std::fprintf(f,"%s[",b?",":""); for (int k=0;k<K;++k) std::fprintf(f,"%s%.9g",k?",":"",bin[b][k]/count[b]); std::fprintf(f,"]"); }
        std::fprintf(f,"]}\n"); std::fflush(f);
    } catch (const std::exception& e) { std::lock_guard<std::mutex> g(lock); error=e.what(); } };
    std::vector<std::thread> pool; for (int i=0;i<std::min(threads,runs);++i) pool.emplace_back(work); for (auto& p:pool) p.join();
    if (f!=stdout) std::fclose(f);
    if (!error.empty()) throw std::runtime_error(error);
} catch (const std::exception& e) { std::cerr<<"overlap_direct: "<<e.what()<<'\n'; return 1; }
