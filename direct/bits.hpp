#pragma once
// Fixed-size bit strings: basis states, permutation masks and regions. Compile with -DNMAX=128, 256, ... for more spins.
#include <cstdint>
#include <cstddef>
#ifndef NMAX
#define NMAX 64
#endif
namespace direct {
struct Bits {
    static constexpr int W=(NMAX+63)/64;
    uint64_t w[W]={};
    static Bits one(int i) { Bits b; b.set(i); return b; }
    void set(int i) { w[i>>6]|=1ull<<(i&63); }
    void flip(int i) { w[i>>6]^=1ull<<(i&63); }
    bool operator[](int i) const { return w[i>>6]>>(i&63)&1; }
    Bits& operator^=(const Bits& o) { for (int k=0;k<W;++k) w[k]^=o.w[k]; return *this; }
    Bits operator^(const Bits& o) const { Bits r=*this; r^=o; return r; }
    Bits operator&(const Bits& o) const { Bits r; for (int k=0;k<W;++k) r.w[k]=w[k]&o.w[k]; return r; }
    Bits operator|(const Bits& o) const { Bits r; for (int k=0;k<W;++k) r.w[k]=w[k]|o.w[k]; return r; }
    Bits minus(const Bits& o) const { Bits r; for (int k=0;k<W;++k) r.w[k]=w[k]&~o.w[k]; return r; }
    bool operator==(const Bits& o) const { for (int k=0;k<W;++k) if (w[k]!=o.w[k]) return false; return true; }
    bool operator!=(const Bits& o) const { return !(*this==o); }
    bool operator<(const Bits& o) const { for (int k=W;k--;) if (w[k]!=o.w[k]) return w[k]<o.w[k]; return false; }
    bool any() const { for (int k=0;k<W;++k) if (w[k]) return true; return false; }
    int count() const { int c=0; for (int k=0;k<W;++k) c+=__builtin_popcountll(w[k]); return c; }
    bool odd(const Bits& o) const { uint64_t x=0; for (int k=0;k<W;++k) x^=w[k]&o.w[k]; return __builtin_popcountll(x)&1; }
};
struct Hash { size_t operator()(const Bits& b) const { uint64_t h=0x9e3779b97f4a7c15ull; for (int k=0;k<Bits::W;++k) { h^=b.w[k]; h*=0xff51afd7ed558ccdull; h^=h>>32; } return h; } };
}
