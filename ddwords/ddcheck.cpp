// Input rows contain t, number of distinct nodes, then (node,count) pairs.
#include "divided.hpp"
#include <iostream>
#include <iomanip>
using namespace ddwords;
int main() {
    int count;
    double t;
    while (std::cin>>t>>count) {
        if (!(t>0) || count<=0) return 1;
        std::vector<int> h;
        for (int i=0;i<count;++i) {
            int x,m;
            if (!(std::cin>>x>>m) || x<0 || m<1) return 1;
            if (x>=int(h.size())) h.resize(std::size_t(x)+1);
            if (h[x]) return 1;
            h[x]=m;
        }
        DD a;
        a.evaluate(h,t);
        std::cout<<std::setprecision(17)<<a.log_value(h,t)<<" "<<a.lambda<<" "<<a.log_scaled<<"\n";
    }
    return std::cin.eof()?0:1;
}
